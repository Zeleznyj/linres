module k_adaptive
!--------------------------------------------------------------------------
!Adaptive integration over the reciprocal unit cell.
!
!For a smooth periodic integrand the uniform grid converges exponentially, so
!it should not simply be replaced by local quadrature rules. The refinement is
!therefore formulated as local corrections of the uniform grid:
!
!   I = T_h[f] + sum_levels sum_{j flagged} D_j,
!   D_j = (T_{h/2} - T_h)[ B_j f ],
!
!where T_h is the sum on the grid with spacing h and B_j is the cubic B-spline
!(support 4h in each direction) centred on the grid point j. The splines add
!up to 1: if all points of a level are flagged the result is exactly the
!uniform grid with half the spacing. Where f is smooth on the scale of h, D_j
!is negligible, whether the neighbours are refined or not.
!
!D_j is the local change of the integral by halving the spacing and is used as
!the error indicator: the points with large D_j (for any of the integrated
!functions) are refined further, on the next level.
!
!Parallelization: every level is one parallel loop over k-points, in which each
!rank gets the same number of points (+-1). The points are ordered in blocks of
!nb^3 (Morton order), so that a rank works on a compact region; D_j that get
!contributions from several ranks are added up by one exchange at the end of
!the level.
!--------------------------------------------------------------------------
use constants
use mpi
use input, only: adaptive_type
use k_integrate, only: find_recvecs
implicit none
private
public :: integrate_adaptive

integer, parameter :: i8 = selected_int_kind(15)
integer, parameter :: nb = 8                !block size (fine points per direction)
integer, parameter :: rad = 3               !support of B_j: 2j-rad..2j+rad in fine points
real(dp), parameter :: bspl(-rad:rad) = [1._dp/48,1._dp/6,23._dp/48,2._dp/3,23._dp/48,1._dp/6,1._dp/48]
!integrals that vanish (or almost vanish) by cancellation are compared to this
!fraction of the integral of the absolute value
real(dp), parameter :: abs_fraction = 0.05_dp

!the k-points of a level: blocks of nb^3 fine points that contain any
type :: plan_t
    integer :: nc(3), nf(3)                 !coarse and fine grid
    logical :: full = .false.               !all coarse points are included
    integer(i8), allocatable :: j(:)        !otherwise their codes, sorted
    integer(i8) :: nblk = 0
    integer(i8), allocatable :: blk(:)      !Morton codes of the blocks, sorted
    integer(i8), allocatable :: first(:)    !index of the first point of each block
    integer(i8) :: npts = 0
end type

!one block: the coarse points j that touch it and their spline values
type :: block_t
    integer :: b0(3), b1(3)                 !fine index range
    integer :: ncand(3)
    integer :: cand(nb/2+2*rad+2,3)
    real(dp) :: t(0:nb-1,nb/2+2*rad+2,3)
    integer :: nj
    integer(i8), allocatable :: jcode(:)
    integer, allocatable :: jc(:,:)
    logical :: need(0:nb-1,0:nb-1,0:nb-1)
    integer :: npts
end type

!hash table: code of a coarse point -> column of the accumulation array
type :: table_t
    integer :: size = 0, used = 0
    integer(i8), allocatable :: key(:)
    integer, allocatable :: val(:)
end type

contains

subroutine integrate_adaptive(func,nout,npar,drive,nk,latt_vecs,opt,I_out,err_est,diff_half,npts_tot)
    !--------------------------------------------------------------------------
    !Args:
    !   func: integrand, func(k,nout), as in integrate_sum_1uc_para
    !   nout: number of integrated functions
    !   npar: the functions form npar tensors of nout/npar components; errors are
    !       measured relative to the largest component of each tensor
    !   drive(npar): .true. for the tensors whose errors control the refinement
    !   nk: the starting grid (must be even)
    !   latt_vecs: lattice vectors as columns
    !   opt: tolerance and limits
    !Returns:
    !   I_out: the integral on rank 0 and zero on the other ranks (so that the sum
    !       over ranks is the integral). No 1/(2 pi)^3 factor.
    !   err_est(npar): estimate of the relative error (statistical: assumes that the
    !       remaining local errors have random signs; it is too small by a factor of a
    !       few, or ~10 for a single isolated peak)
    !   diff_half(npar): relative difference of the uniform nk and nk/2 grids
    !   npts_tot: number of evaluated k-points
    !--------------------------------------------------------------------------
    interface
        function func(k,n)
            import
            real(dp), intent(in):: k(3)
            integer, intent(in) :: n
            real(dp) :: func(n)
        end function func
    end interface
    integer, intent(in) :: nout, npar, nk(3)
    logical, intent(in) :: drive(npar)
    real(dp), intent(in) :: latt_vecs(3,3)
    type(adaptive_type), intent(in) :: opt
    real(dp), intent(out) :: I_out(nout), err_est(npar), diff_half(npar)

    real(dp) :: rec_vecs(3,3), vol, tau, scale(npar), rest2(npar), r2(npar)
    real(dp), allocatable :: total(:), base(:), dsum(:), absint(:), abs1(:), err(:,:)
    integer(i8), allocatable :: jown(:), kids(:)
    integer(i8), intent(out) :: npts_tot
    integer(i8) :: nj, nmark
    type(plan_t) :: plan, next
    integer :: rank, ierr, lev, p, nc
    real(dp) :: max_kpts
    logical :: limited

    call mpi_comm_rank(mpi_comm_world,rank,ierr)
    if (any(mod(nk,2) /= 0) .or. any(nk < 8)) then
        if (rank == 0) write(*,*) 'ERROR: adaptive integration needs nk that is even and at least 8'
        call mpi_abort(mpi_comm_world,1,ierr)
    endif

    call find_recvecs(latt_vecs,rec_vecs,vol)
    max_kpts = opt%max_kpts
    if (max_kpts == 0._dp) max_kpts = 30*product(dble(nk))
    limited = .false.
    nc = nout/npar
    allocate(total(nout), base(nout), dsum(nout), absint(npar), abs1(npar))
    rest2 = 0._dp
    npts_tot = 0

    if (rank == 0) then
        write(*,*)
        write(*,*) 'Adaptive integration, tolerance', opt%tol
        write(*,'(A)') '   level              grid   corrections      k-points       to refine'
    endif

    !level 0 contains all the points of the nk/2 grid: its result is the nk grid
    allocate(kids(0))
    call make_plan(plan,nk/2,.true.,kids)
    lev = 0
    do
        call do_level(func,nout,npar,plan,rec_vecs,vol,base,dsum,abs1,jown,err)
        npts_tot = npts_tot + plan%npts
        if (lev == 0) then
            total = base
            absint = abs1
        endif
        total = total + dsum
        do p=1,npar
            scale(p) = max(abs_fraction*absint(p), maxval(abs(total((p-1)*nc+1:p*nc))), tiny(1._dp))
            if (lev == 0) diff_half(p) = maxval(abs(dsum((p-1)*nc+1:p*nc)))/scale(p)
        end do

        tau = huge(1._dp)
        if (lev < opt%max_level) call find_threshold(err,scale,drive,opt%tol,tau)
        do
            !children of the points above the threshold
            call mark(jown,err,scale,drive,tau,plan%nf,plan%nc,nmark,kids)
            if (nmark == 0) exit
            call make_plan(next,plan%nf,.false.,kids)
            if (max_kpts < 0._dp .or. dble(npts_tot+next%npts) <= max_kpts) exit
            limited = .true.
            tau = 1.3_dp*tau
        end do

        if (rank == 0) then
            nj = size(plan%j,kind=i8)
            if (plan%full) nj = product(int(plan%nc,i8))
            write(*,'(I8,3X,I5,A,I5,A,I5,I14,I14,I16)') lev, plan%nf(1),'x',plan%nf(2),'x',plan%nf(3), nj, plan%npts, nmark
        endif

        !squared errors of the points that are not refined
        call sum_rest(err,scale,drive,tau,r2)
        rest2 = rest2 + r2
        if (nmark == 0) exit
        plan = next
        lev = lev + 1
    end do

    err_est = sqrt(rest2)/scale
    I_out = 0._dp
    if (rank == 0) then
        I_out = total
        write(*,*) 'total number of evaluated k-points', npts_tot
        if (limited) then
            write(*,*) 'WARNING: refinement was limited by adaptive.max_kpts, the tolerance is not reached.'
            write(*,*) '  (Typical for tensors that vanish by symmetry: remove their formulas from adaptive.formulas)'
        endif
    endif
end subroutine

subroutine do_level(func,nout,npar,plan,rec_vecs,vol,base,dsum,absint,jown,err)
    !--------------------------------------------------------------------------
    !Evaluates D_j for all the coarse points of the plan.
    !
    !Returns (base, dsum, absint on all ranks):
    !   base(nout): the sum over the coarse grid (meaningful only for a full level)
    !   dsum(nout): sum_j D_j
    !   absint(npar): integral of the largest component of |f| for each tensor
    !   jown(:): codes of the coarse points owned by this rank
    !   err(npar,:): largest component of |D_j| of each tensor for these points
    !--------------------------------------------------------------------------
    interface
        function func(k,n)
            import
            real(dp), intent(in):: k(3)
            integer, intent(in) :: n
            real(dp) :: func(n)
        end function func
    end interface
    integer, intent(in) :: nout, npar
    type(plan_t), intent(in) :: plan
    real(dp), intent(in) :: rec_vecs(3,3), vol
    real(dp), intent(out) :: base(nout), dsum(nout), absint(npar)
    integer(i8), allocatable, intent(out) :: jown(:)
    real(dp), allocatable, intent(out) :: err(:,:)

    integer, parameter :: np_max = nb**3
    type(block_t) :: b
    type(table_t) :: tab
    integer :: rank, ntasks, ierr
    integer(i8) :: ls, lf, ib, ip
    integer :: nc, i1, i2, i3, n, j, p, slot, nown, r, cap, nfree, i, total_send, total_recv
    integer :: x(3), dest
    real(dp) :: wf, wc, v, kf(3), k(3), sred(2*nout+npar), rred(2*nout+npar)
    real(dp), allocatable :: F(:,:), C(:,:), A(:,:), Dl(:,:), Dtmp(:,:), vsend(:,:), vrecv(:,:), sum1(:)
    integer, allocatable :: left(:), free(:), itmp(:), px(:,:)
    logical, allocatable :: remote(:)
    integer, allocatable :: scount(:), rcount(:), sdis(:), rdis(:), fill(:), perm(:)
    integer(i8), allocatable :: ksend(:), krecv(:), kslot(:), k8(:)
    integer :: vtype

    call mpi_comm_rank(mpi_comm_world,rank,ierr)
    call mpi_comm_size(mpi_comm_world,ntasks,ierr)
    nc = nout/npar
    wc = vol/product(dble(plan%nc))
    wf = wc/8
    ls = first_point(plan,rank,ntasks)
    lf = first_point(plan,rank+1,ntasks) - 1

    cap = 256
    allocate(Dl(nout,cap), left(cap), remote(cap), kslot(cap), free(cap))
    nfree = cap
    free = [(cap+1-i, i=1,cap)]
    call table_init(tab,1024)
    allocate(jown(256), err(npar,256))
    nown = 0
    allocate(F(nout,np_max), px(3,np_max), sum1(nout))
    base = 0._dp
    dsum = 0._dp
    absint = 0._dp

    !-------- loop over the blocks that contain points of this rank --------
    if (lf >= ls) then
    do ib=find_block(plan,ls),find_block(plan,lf)
        call make_block(plan,plan%blk(ib),b)

        !evaluate the function
        ip = plan%first(ib) - 1
        n = 0
        do i1=0,b%b1(1)-b%b0(1)
            do i2=0,b%b1(2)-b%b0(2)
                do i3=0,b%b1(3)-b%b0(3)
                    if (.not. b%need(i1,i2,i3)) cycle
                    ip = ip + 1
                    if (ip < ls .or. ip > lf) cycle
                    n = n + 1
                    px(:,n) = [i1,i2,i3]
                    x = b%b0 + px(:,n)
                    kf = dble(x)/dble(plan%nf)
                    k = matmul(rec_vecs,kf)
                    F(:,n) = func(k,nout)
                    if (all(mod(x,2) == 0)) base = base + wc*F(:,n)
                    do p=1,npar
                        absint(p) = absint(p) + wf*maxval(abs(F((p-1)*nc+1:p*nc,n)))
                    end do
                end do
            end do
        end do

        !contributions of these points to D_j
        allocate(C(n,b%nj), A(nout,b%nj))
        do j=1,b%nj
            do i=1,n
                v = b%t(px(1,i),b%jc(1,j),1)*b%t(px(2,i),b%jc(2,j),2)*b%t(px(3,i),b%jc(3,j),3)
                x = b%b0 + px(:,i)
                C(i,j) = wf*v
                if (all(mod(x,2) == 0)) C(i,j) = (wf-wc)*v
            end do
        end do
        call dgemm('N','N',nout,b%nj,n,1._dp,F,nout,C,n,0._dp,A,nout)

        do j=1,b%nj
            slot = table_get(tab,b%jcode(j))
            if (slot == 0) then
                if (nfree == 0) call grow()
                slot = free(nfree)
                nfree = nfree - 1
                call table_put(tab,b%jcode(j),slot)
                kslot(slot) = b%jcode(j)
                Dl(:,slot) = 0._dp
                call blocks_of_j(b%jcode(j),left(slot),remote(slot))
            endif
            Dl(:,slot) = Dl(:,slot) + A(:,j)
            left(slot) = left(slot) - 1
            if (left(slot) == 0 .and. .not. remote(slot)) then
                !complete: only the norm has to be kept
                call finish(kslot(slot),Dl(:,slot))
                call table_del(tab,kslot(slot))
                nfree = nfree + 1
                free(nfree) = slot
            endif
        end do
        deallocate(C,A)
    end do
    endif

    !-------- corrections shared by several ranks: add up at the owner --------
    allocate(scount(0:ntasks-1), rcount(0:ntasks-1), sdis(0:ntasks-1), rdis(0:ntasks-1), fill(0:ntasks-1))
    scount = 0
    do i=1,tab%size
        if (tab%key(i) < 0) cycle
        dest = owner(tab%key(i))
        scount(dest) = scount(dest) + 1
    end do
    call mpi_alltoall(scount,1,mpi_integer,rcount,1,mpi_integer,mpi_comm_world,ierr)
    sdis(0) = 0
    rdis(0) = 0
    do r=1,ntasks-1
        sdis(r) = sdis(r-1) + scount(r-1)
        rdis(r) = rdis(r-1) + rcount(r-1)
    end do
    total_send = sum(scount)
    total_recv = sum(rcount)
    allocate(ksend(total_send), vsend(nout,total_send), krecv(total_recv), vrecv(nout,total_recv))
    fill = sdis
    do i=1,tab%size
        if (tab%key(i) < 0) cycle
        dest = owner(tab%key(i))
        fill(dest) = fill(dest) + 1
        ksend(fill(dest)) = tab%key(i)
        vsend(:,fill(dest)) = Dl(:,tab%val(i))
    end do
    deallocate(Dl)
    call mpi_alltoallv(ksend,scount,sdis,mpi_integer8,krecv,rcount,rdis,mpi_integer8,mpi_comm_world,ierr)
    call mpi_type_contiguous(nout,mpi_double_precision,vtype,ierr)
    call mpi_type_commit(vtype,ierr)
    call mpi_alltoallv(vsend,scount,sdis,vtype,vrecv,rcount,rdis,vtype,mpi_comm_world,ierr)
    call mpi_type_free(vtype,ierr)
    deallocate(vsend)

    allocate(perm(total_recv))
    call sort_keys(krecv,perm)
    i = 1
    do while (i <= total_recv)
        sum1 = vrecv(:,perm(i))
        j = i + 1
        do while (j <= total_recv)
            if (krecv(j) /= krecv(i)) exit
            sum1 = sum1 + vrecv(:,perm(j))
            j = j + 1
        end do
        call finish(krecv(i),sum1)
        i = j
    end do

    k8 = jown(1:nown)
    call move_alloc(k8,jown)
    Dtmp = err(:,1:nown)
    call move_alloc(Dtmp,err)

    sred(1:nout) = base
    sred(nout+1:2*nout) = dsum
    sred(2*nout+1:) = absint
    call mpi_allreduce(sred,rred,2*nout+npar,mpi_double_precision,mpi_sum,mpi_comm_world,ierr)
    base = rred(1:nout)
    dsum = rred(nout+1:2*nout)
    absint = rred(2*nout+1:)

contains

    subroutine finish(code,D)
        !D_j is complete: add to the integral, store the norms
        integer(i8), intent(in) :: code
        real(dp), intent(in) :: D(nout)
        integer :: q
        if (nown == size(jown)) then
            allocate(k8(2*nown), Dtmp(npar,2*nown))
            k8(1:nown) = jown
            Dtmp(:,1:nown) = err
            call move_alloc(k8,jown)
            call move_alloc(Dtmp,err)
        endif
        nown = nown + 1
        jown(nown) = code
        do q=1,npar
            err(q,nown) = maxval(abs(D((q-1)*nc+1:q*nc)))
        end do
        dsum = dsum + D
    end subroutine

    subroutine grow()
        !doubles the accumulation arrays
        integer :: q
        logical, allocatable :: ltmp(:)
        allocate(Dtmp(nout,2*cap))
        Dtmp(:,1:cap) = Dl
        call move_alloc(Dtmp,Dl)
        allocate(itmp(2*cap)); itmp(1:cap) = left; call move_alloc(itmp,left)
        allocate(ltmp(2*cap)); ltmp(1:cap) = remote; call move_alloc(ltmp,remote)
        allocate(k8(2*cap)); k8(1:cap) = kslot; call move_alloc(k8,kslot)
        allocate(itmp(2*cap)); itmp(1:cap) = [(2*cap+1-q, q=1,cap)]; call move_alloc(itmp,free)
        nfree = cap
        cap = 2*cap
    end subroutine

    integer function owner(code)
        !rank of the first point of the block that contains the point j itself
        integer(i8), intent(in) :: code
        integer(i8) :: ibl
        integer :: c1(3)
        c1 = 2*decode(code,plan%nc)
        ibl = search(plan%blk,morton(c1/nb))
        owner = rank_of_point(plan,plan%first(ibl),ntasks)
    end function

    subroutine blocks_of_j(code,nmine,other)
        !nmine: number of blocks touched by B_j with points on this rank
        !other: B_j also touches points of other ranks
        integer(i8), intent(in) :: code
        integer, intent(out) :: nmine
        logical, intent(out) :: other
        integer :: c1(3), bl(2*rad+1,3), nbl(3), d, o, q, a1, a2, a3
        integer(i8) :: ibl
        c1 = decode(code,plan%nc)
        nbl = 0
        do d=1,3
            do o=-rad,rad
                q = modulo(2*c1(d)+o,plan%nf(d))/nb
                if (any(bl(1:nbl(d),d) == q)) cycle
                nbl(d) = nbl(d) + 1
                bl(nbl(d),d) = q
            end do
        end do
        nmine = 0
        other = .false.
        do a1=1,nbl(1)
            do a2=1,nbl(2)
                do a3=1,nbl(3)
                    ibl = search(plan%blk,morton([bl(a1,1),bl(a2,2),bl(a3,3)]))
                    if (plan%first(ibl) <= lf .and. plan%first(ibl+1)-1 >= ls) nmine = nmine + 1
                    if (plan%first(ibl) < ls .or. plan%first(ibl+1)-1 > lf) other = .true.
                end do
            end do
        end do
    end subroutine
end subroutine

!==========================================================================
! refinement control
!==========================================================================

function indicator(err,scale,drive) result(e)
    !largest relative error among the tensors that control the refinement
    real(dp), intent(in) :: err(:,:), scale(:)
    logical, intent(in) :: drive(:)
    real(dp), allocatable :: e(:)
    integer :: j
    allocate(e(size(err,2)))
    do j=1,size(err,2)
        e(j) = maxval(err(:,j)/scale,mask=drive)
    end do
end function

subroutine sum_rest(err,scale,drive,tau,r2)
    !sum of the squared errors of the points with indicator < tau, for each tensor
    real(dp), intent(in) :: err(:,:), scale(:), tau
    logical, intent(in) :: drive(:)
    real(dp), intent(out) :: r2(:)
    real(dp) :: r1(size(r2))
    real(dp), allocatable :: e(:)
    integer :: j, ierr
    e = indicator(err,scale,drive)
    r1 = 0._dp
    do j=1,size(e)
        if (e(j) < tau) r1 = r1 + err(:,j)**2
    end do
    call mpi_allreduce(r1,r2,size(r2),mpi_double_precision,mpi_sum,mpi_comm_world,ierr)
end subroutine

subroutine find_threshold(err,scale,drive,tol,tau)
    !--------------------------------------------------------------------------
    !The largest tau such that the errors of the points with indicator < tau, added
    !up incoherently, stay below tol for all the tensors that control the refinement
    !--------------------------------------------------------------------------
    real(dp), intent(in) :: err(:,:), scale(:), tol
    logical, intent(in) :: drive(:)
    real(dp), intent(out) :: tau
    real(dp) :: r2(size(scale)), emax, e1, lo, hi, mid
    real(dp), allocatable :: e(:)
    integer :: it, ierr

    e = indicator(err,scale,drive)
    e1 = 0._dp
    if (size(e) > 0) e1 = maxval(e)
    call mpi_allreduce(e1,emax,1,mpi_double_precision,mpi_max,mpi_comm_world,ierr)
    tau = huge(1._dp)
    call sum_rest(err,scale,drive,tau,r2)
    if (.not. too_large(r2)) return
    hi = emax*1.0001_dp
    lo = min(tol,hi)*1.0e-6_dp
    do it=1,24
        mid = sqrt(lo*hi)
        call sum_rest(err,scale,drive,mid,r2)
        if (too_large(r2)) then
            hi = mid
        else
            lo = mid
        endif
    end do
    tau = lo
contains
    logical function too_large(r)
        real(dp), intent(in) :: r(:)
        too_large = any(drive .and. sqrt(r)/scale > tol)
    end function
end subroutine

subroutine mark(jown,err,scale,drive,tau,nf,nc,nmark,kids)
    !--------------------------------------------------------------------------
    !Points with indicator >= tau are refined: their children are the points
    !2j + (-1..1)^3 of the grid nf. The sorted list of children is returned on
    !all ranks.
    !--------------------------------------------------------------------------
    integer(i8), intent(in) :: jown(:)
    real(dp), intent(in) :: err(:,:), scale(:), tau
    logical, intent(in) :: drive(:)
    integer, intent(in) :: nf(3), nc(3)
    integer(i8), intent(out) :: nmark
    integer(i8), allocatable, intent(inout) :: kids(:)

    real(dp), allocatable :: e(:)
    integer(i8), allocatable :: loc(:)
    integer(i8) :: nm
    integer :: ntasks, ierr, n, j, a1, a2, a3, c(3), r
    integer, allocatable :: cnt(:), dis(:), perm(:)

    e = indicator(err,scale,drive)
    nm = count(e >= tau)
    call mpi_allreduce(nm,nmark,1,mpi_integer8,mpi_sum,mpi_comm_world,ierr)
    if (allocated(kids)) deallocate(kids)
    if (nmark == 0) then
        allocate(kids(0))
        return
    endif
    allocate(loc(27*nm))
    n = 0
    do j=1,size(e)
        if (e(j) < tau) cycle
        c = decode(jown(j),nc)
        do a1=-1,1
            do a2=-1,1
                do a3=-1,1
                    n = n + 1
                    loc(n) = encode(modulo(2*c+[a1,a2,a3],nf),nf)
                end do
            end do
        end do
    end do
    call sort_unique(loc)
    call mpi_comm_size(mpi_comm_world,ntasks,ierr)
    allocate(cnt(ntasks), dis(ntasks))
    n = size(loc)
    call mpi_allgather(n,1,mpi_integer,cnt,1,mpi_integer,mpi_comm_world,ierr)
    dis(1) = 0
    do r=2,ntasks
        dis(r) = dis(r-1) + cnt(r-1)
    end do
    allocate(kids(sum(cnt)))
    call mpi_allgatherv(loc,n,mpi_integer8,kids,cnt,dis,mpi_integer8,mpi_comm_world,ierr)
    call sort_unique(kids)
end subroutine

!==========================================================================
! distribution of the k-points
!==========================================================================

subroutine make_plan(plan,nc,full,jcodes)
    !--------------------------------------------------------------------------
    !List of the blocks and numbers of points needed for the coarse points jcodes
    !(or for all of them) of the grid nc. Collective.
    !--------------------------------------------------------------------------
    type(plan_t), intent(out) :: plan
    integer, intent(in) :: nc(3)
    logical, intent(in) :: full
    integer(i8), intent(in) :: jcodes(:)

    integer :: a1, a2, a3, d, o, c(3), lo(3), rank, ntasks, ierr, r
    integer(i8) :: i, n, nbk, last
    integer, allocatable :: cnt(:), loc(:), ncnt(:), dis(:)
    integer :: q(0:2,3), nq(3), s
    type(block_t) :: b

    plan%nc = nc
    plan%nf = 2*nc
    plan%full = full
    plan%j = jcodes
    if (full) then
        lo = (plan%nf-1)/nb + 1
        allocate(plan%blk(product(int(lo,i8))))
        n = 0
        do a1=0,lo(1)-1
            do a2=0,lo(2)-1
                do a3=0,lo(3)-1
                    n = n + 1
                    plan%blk(n) = morton([a1,a2,a3])
                end do
            end do
        end do
        call sort_unique(plan%blk)
    else
        !blocks touched by the splines (at most 3 in each direction, when the last
        !block is a short one)
        allocate(plan%blk(0:1024))
        n = 0
        last = -1
        do i=1,size(jcodes,kind=i8)
            c = decode(jcodes(i),nc)
            do d=1,3
                nq(d) = 0
                do o=-rad,rad
                    s = modulo(2*c(d)+o,plan%nf(d))/nb
                    if (any(q(0:nq(d)-1,d) == s)) cycle
                    q(nq(d),d) = s
                    nq(d) = nq(d) + 1
                end do
            end do
            do a1=0,nq(1)-1
                do a2=0,nq(2)-1
                    do a3=0,nq(3)-1
                        if (n > ubound(plan%blk,1)-1) call compress()
                        n = n + 1
                        plan%blk(n) = morton([q(a1,1),q(a2,2),q(a3,3)])
                    end do
                end do
            end do
        end do
        plan%blk = plan%blk(1:n)
        call sort_unique(plan%blk)
    endif
    nbk = size(plan%blk,kind=i8)
    plan%nblk = nbk

    !numbers of points in the blocks, counted in parallel
    call mpi_comm_rank(mpi_comm_world,rank,ierr)
    call mpi_comm_size(mpi_comm_world,ntasks,ierr)
    allocate(cnt(nbk), ncnt(0:ntasks-1), dis(0:ntasks-1))
    do r=0,ntasks-1
        dis(r) = int(r*nbk/ntasks)
        ncnt(r) = int((r+1)*nbk/ntasks) - dis(r)
    end do
    allocate(loc(ncnt(rank)))
    do i=1,ncnt(rank)
        if (full) then
            c = min(nb,plan%nf-nb*unmorton(plan%blk(dis(rank)+i)))
            loc(i) = product(c)
        else
            call make_block(plan,plan%blk(dis(rank)+i),b)
            loc(i) = b%npts
        endif
    end do
    call mpi_allgatherv(loc,ncnt(rank),mpi_integer,cnt,ncnt,dis,mpi_integer,mpi_comm_world,ierr)
    allocate(plan%first(nbk+1))
    plan%first(1) = 1
    do i=1,nbk
        plan%first(i+1) = plan%first(i) + cnt(i)
    end do
    plan%npts = plan%first(nbk+1) - 1

contains
    subroutine compress()
        !removes duplicates and makes space
        integer(i8), allocatable :: t(:), t2(:)
        t = plan%blk(1:n)
        call sort_unique(t)
        n = size(t,kind=i8)
        allocate(t2(0:max(1024_i8,4*n)))
        t2(1:n) = t
        call move_alloc(t2,plan%blk)
    end subroutine
end subroutine

subroutine make_block(plan,code,b)
    !coarse points that touch a block, their splines and the points needed
    type(plan_t), intent(in) :: plan
    integer(i8), intent(in) :: code
    type(block_t), intent(inout) :: b

    integer :: d, j, jm, o, f, a1, a2, a3, i1, i2, i3
    integer(i8) :: cj

    b%b0 = nb*unmorton(code)
    b%b1 = min(b%b0+nb-1,plan%nf-1)
    b%t = 0._dp
    b%ncand = 0
    do d=1,3
        do j=(b%b0(d)-rad)/2-1,(b%b1(d)+rad)/2+1
            jm = modulo(j,plan%nc(d))
            if (any(b%cand(1:b%ncand(d),d) == jm)) cycle
            i1 = b%ncand(d) + 1
            if (i1 > size(b%cand,1)) stop 'k_adaptive: too many candidates'
            b%t(:,i1,d) = 0._dp
            do o=-rad,rad
                f = modulo(2*jm+o,plan%nf(d)) - b%b0(d)
                if (f >= 0 .and. f <= b%b1(d)-b%b0(d)) b%t(f,i1,d) = b%t(f,i1,d) + bspl(o)
            end do
            if (all(b%t(:,i1,d) == 0._dp)) cycle
            b%ncand(d) = i1
            b%cand(i1,d) = jm
        end do
    end do

    if (.not. allocated(b%jcode)) allocate(b%jcode(size(b%cand,1)**3), b%jc(3,size(b%cand,1)**3))
    b%nj = 0
    b%need = .false.
    do a3=1,b%ncand(3)
        do a2=1,b%ncand(2)
            do a1=1,b%ncand(1)
                cj = encode([b%cand(a1,1),b%cand(a2,2),b%cand(a3,3)],plan%nc)
                if (.not. plan%full) then
                    if (search(plan%j,cj) == 0) cycle
                endif
                b%nj = b%nj + 1
                b%jcode(b%nj) = cj
                b%jc(:,b%nj) = [a1,a2,a3]
                do i3=0,nb-1
                    if (b%t(i3,a3,3) == 0._dp) cycle
                    do i2=0,nb-1
                        if (b%t(i2,a2,2) == 0._dp) cycle
                        do i1=0,nb-1
                            if (b%t(i1,a1,1) /= 0._dp) b%need(i1,i2,i3) = .true.
                        end do
                    end do
                end do
            end do
        end do
    end do
    b%npts = count(b%need)
end subroutine

pure integer(i8) function first_point(plan,rank,ntasks)
    type(plan_t), intent(in) :: plan
    integer, intent(in) :: rank, ntasks
    first_point = (rank*plan%npts)/ntasks + 1
end function

pure integer function rank_of_point(plan,ip,ntasks) result(r)
    type(plan_t), intent(in) :: plan
    integer(i8), intent(in) :: ip
    integer, intent(in) :: ntasks
    r = int(((ip-1)*ntasks)/plan%npts)
    do while (r < ntasks-1)
        if (first_point(plan,r+1,ntasks) > ip) exit
        r = r + 1
    end do
    do while (r > 0)
        if (first_point(plan,r,ntasks) <= ip) exit
        r = r - 1
    end do
end function

pure integer(i8) function find_block(plan,ip) result(lo)
    !the block that contains the point ip
    type(plan_t), intent(in) :: plan
    integer(i8), intent(in) :: ip
    integer(i8) :: hi, mid
    lo = 1
    hi = plan%nblk
    do while (lo < hi)
        mid = (lo+hi+1)/2
        if (plan%first(mid) <= ip) then
            lo = mid
        else
            hi = mid - 1
        endif
    end do
end function

!==========================================================================
! integer codes, sorting, hash table
!==========================================================================

pure integer(i8) function encode(c,n)
    integer, intent(in) :: c(3), n(3)
    encode = c(3) + int(n(3),i8)*(c(2) + int(n(2),i8)*c(1))
end function

pure function decode(code,n) result(c)
    integer(i8), intent(in) :: code
    integer, intent(in) :: n(3)
    integer :: c(3)
    integer(i8) :: q
    c(3) = int(mod(code,int(n(3),i8)))
    q = code/n(3)
    c(2) = int(mod(q,int(n(2),i8)))
    c(1) = int(q/n(2))
end function

pure integer(i8) function morton(c)
    integer, intent(in) :: c(3)
    integer :: i, d
    morton = 0
    do i=0,19
        do d=1,3
            if (btest(c(d),i)) morton = ibset(morton,3*i+3-d)
        end do
    end do
end function

pure function unmorton(code) result(c)
    integer(i8), intent(in) :: code
    integer :: c(3)
    integer :: i, d
    c = 0
    do i=0,19
        do d=1,3
            if (btest(code,3*i+3-d)) c(d) = ibset(c(d),i)
        end do
    end do
end function

pure integer(i8) function search(list,key) result(pos)
    !index of key in a sorted list, 0 if it is not there
    integer(i8), intent(in) :: list(:), key
    integer(i8) :: lo, hi
    lo = 1
    hi = size(list,kind=i8)
    pos = 0
    do while (lo <= hi)
        pos = (lo+hi)/2
        if (list(pos) == key) return
        if (list(pos) < key) then
            lo = pos + 1
        else
            hi = pos - 1
        endif
    end do
    pos = 0
end function

subroutine sort_keys(a,perm)
    !merge sort; perm: original positions
    integer(i8), intent(inout) :: a(:)
    integer, intent(out), optional :: perm(:)
    integer(i8), allocatable :: b(:)
    integer, allocatable :: p(:), q(:)
    integer :: n, w, i, j, l, lo, mid, hi

    n = size(a)
    allocate(p(n), q(n), b(n))
    p = [(i, i=1,n)]
    w = 1
    do while (w < n)
        do lo=1,n,2*w
            mid = min(lo+w,n+1)
            hi = min(lo+2*w,n+1)
            i = lo
            j = mid
            do l=lo,hi-1
                if (i < mid .and. (j >= hi .or. a(min(i,n)) <= a(min(j,n)))) then
                    b(l) = a(i); q(l) = p(i); i = i + 1
                else
                    b(l) = a(j); q(l) = p(j); j = j + 1
                endif
            end do
        end do
        a = b
        p = q
        w = 2*w
    end do
    if (present(perm)) perm = p
end subroutine

subroutine sort_unique(a)
    integer(i8), allocatable, intent(inout) :: a(:)
    integer(i8), allocatable :: b(:)
    integer :: i, n
    b = a
    call sort_keys(b)
    n = 0
    do i=1,size(b)
        if (n > 0) then
            if (b(i) == b(n)) cycle
        endif
        n = n + 1
        b(n) = b(i)
    end do
    a = b(1:n)
end subroutine

subroutine table_init(t,n)
    type(table_t), intent(inout) :: t
    integer, intent(in) :: n                !power of 2
    if (allocated(t%key)) deallocate(t%key,t%val)
    allocate(t%key(n), t%val(n))
    t%key = -1
    t%val = 0
    t%size = n
    t%used = 0
end subroutine

pure integer function table_slot(t,key) result(i)
    !position of key, or of the free place where it belongs
    type(table_t), intent(in) :: t
    integer(i8), intent(in) :: key
    i = hash(key,t%size)
    do while (t%key(i) /= -1 .and. t%key(i) /= key)
        i = iand(i,t%size-1) + 1
    end do
end function

pure integer function hash(key,n)
    integer(i8), intent(in) :: key
    integer, intent(in) :: n
    integer(i8) :: h
    h = ieor(key,ishft(key,-15))
    h = iand(h,2147483647_i8)*2654435769_i8
    h = ieor(h,ishft(h,-17))
    hash = int(iand(h,int(n-1,i8))) + 1
end function

pure integer function table_get(t,key)
    type(table_t), intent(in) :: t
    integer(i8), intent(in) :: key
    integer :: i
    i = table_slot(t,key)
    table_get = 0
    if (t%key(i) == key) table_get = t%val(i)
end function

subroutine table_put(t,key,val)
    type(table_t), intent(inout) :: t
    integer(i8), intent(in) :: key
    integer, intent(in) :: val
    type(table_t) :: old
    integer :: i
    if (2*(t%used+1) > t%size) then
        old = t
        call table_init(t,2*old%size)
        do i=1,old%size
            if (old%key(i) /= -1) call insert(old%key(i),old%val(i))
        end do
    endif
    call insert(key,val)
contains
    subroutine insert(k,v)
        integer(i8), intent(in) :: k
        integer, intent(in) :: v
        integer :: p
        p = table_slot(t,k)
        if (t%key(p) == -1) t%used = t%used + 1
        t%key(p) = k
        t%val(p) = v
    end subroutine
end subroutine

subroutine table_del(t,key)
    !linear probing with backward shift, so that no deleted markers are needed
    type(table_t), intent(inout) :: t
    integer(i8), intent(in) :: key
    integer :: i, j, h
    i = table_slot(t,key)
    if (t%key(i) /= key) return
    j = i
    do
        j = iand(j,t%size-1) + 1
        if (t%key(j) == -1) exit
        h = hash(t%key(j),t%size)
        !can the entry at j move to the hole at i?
        if (modulo(j-h,t%size) >= modulo(j-i,t%size)) then
            t%key(i) = t%key(j)
            t%val(i) = t%val(j)
            i = j
        endif
    end do
    t%key(i) = -1
    t%val(i) = 0
    t%used = t%used - 1
end subroutine

end module

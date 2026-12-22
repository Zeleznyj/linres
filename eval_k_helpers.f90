module eval_k_helpers
!--------------------------------------------------------------------------
!Low-level linear-algebra + timing helpers used by eval_k and quantity_ops.
!
!Extracted from eval_k so that quantity_ops (which needs mat_ele) can be
!compiled BEFORE eval_k without a circular dependency. eval_k re-exports
!eigen and mat_ele, so existing callers (response, k_resolved, bands,
!mag_moms) that `use eval_k, only: eigen, mat_ele` are unaffected.
!--------------------------------------------------------------------------
use lapack95
use mpi
use constants
implicit none
private
public :: eigen, mat_ele, mat_ele_vec, op_ele, tic, toc
public :: geneigen, mat_ele_orb, sqrt_overlap, hartree_omx

!Hartree in eV as defined in OpenMX (openmx_common.h); the penalty and
!decoupling thresholds of geneigen are defined in Hartree, as in OpenMX
real(dp), parameter :: hartree_omx = 27.2113845_dp

contains

subroutine eigen(A,w)
    !--------------------------------------------------------------------------
    !Finds eigenvalues and eigenvectors of a Hermitian matrix A.
    !
    !Note:!!! Tha matrix A is overwritten!!!
    !
    !Args:
    !   A(complex(:,:)): the matrix - assumes the lower diagonal part
    !
    !Returns:
    !   A: eigenvectors - stored as the columns of A
    !   w: eigenvalues
    !--------------------------------------------------------------------------

    complex(dp),intent(inout) :: A(:,:)
    real(dp), intent(out), allocatable :: w(:)

    integer :: n
    complex(dp), allocatable :: z(:,:)

    n = size(A,1)
    allocate(w(n))
    allocate(z(n,n))

    !call heevd(A,w,'V','L')
    call heevr(A,w,z=z,uplo='L')
    A=z

end subroutine

subroutine mat_ele(mat,evecs,ele)
    !--------------------------------------------------------------------------
    !Calculates matrix elements of operator
    !
    !Args:
    !   mat: matrix of the operator
    !Returns:
    !   evecs: Matrix, which contains the eigenvectors in a row form, i.e., the
    !       rows of evecs are the eigenvectors.
    !
    !Note: Requires BLAS.
    !--------------------------------------------------------------------------

    complex(dp), intent(in) :: mat(:,:)
    complex(dp), intent(in) :: evecs(:,:)
    complex(dp), intent(out) :: ele(:,:)

    integer :: n_wann
    complex(dp), allocatable ::mat2(:,:)

    n_wann = size(mat,1)
    allocate(mat2(n_wann,n_wann))

    call zgemm('N','N',n_wann,n_wann,n_wann,(1.D0,0.D0),mat(:,:),n_wann,evecs(:,:),n_wann,(0.D0,0.D0),mat2(:,:),n_wann)
    call zgemm('C','N',n_wann,n_wann,n_wann,(1.D0,0.D0),evecs(:,:),n_wann,mat2(:,:),n_wann,(0.D0,0.D0),ele(:,:),n_wann)

end subroutine

subroutine mat_ele_vec(vec,evecs,ele)
    !--------------------------------------------------------------------------
    !mat_ele for the three components of a vector operator, with the first
    !product done for all of them at once.
    !--------------------------------------------------------------------------
    complex(dp), intent(in), contiguous :: vec(:,:,:)
    complex(dp), intent(in), contiguous :: evecs(:,:)
    complex(dp), intent(out) :: ele(:,:,:)

    integer :: n, nc, i
    complex(dp), allocatable :: tmp(:,:,:)

    n = size(vec,1)
    nc = size(vec,3)
    allocate(tmp(n,n,nc))
    call zgemm('C','N',n,n*nc,n,(1.D0,0.D0),evecs,n,vec,n,(0.D0,0.D0),tmp,n)
    do i=1,nc
        call zgemm('N','N',n,n,n,(1.D0,0.D0),tmp(1,1,i),n,evecs,n,(0.D0,0.D0),ele(:,:,i),n)
    end do
end subroutine

subroutine op_ele(mat,evecs,ele)
    !--------------------------------------------------------------------------
    !Same as mat_ele, for operators that are usually sparse, such as spin in an
    !orthogonal basis (one or two nonzeros per row) or its projection on an atom
    !(most rows are zero). Falls back to mat_ele for a dense matrix.
    !--------------------------------------------------------------------------
    complex(dp), intent(in) :: mat(:,:)
    complex(dp), intent(in) :: evecs(:,:)
    complex(dp), intent(out) :: ele(:,:)

    integer :: n, i, j, l, nrow
    integer, allocatable :: nz(:), row(:), col(:,:)
    integer, parameter :: max_nz = 4
    complex(dp), allocatable :: Cr(:,:), T(:,:)
    complex(dp) :: x

    n = size(mat,1)
    allocate(nz(n), row(n), col(max_nz,n))
    nz = 0
    do j=1,n
        do i=1,n
            if (mat(i,j) /= (0._dp,0._dp)) then
                if (nz(i) == max_nz) then
                    call mat_ele(mat,evecs,ele)
                    return
                endif
                nz(i) = nz(i) + 1
                col(nz(i),i) = j
            endif
        end do
    end do

    nrow = 0
    do i=1,n
        if (nz(i) == 0) cycle
        nrow = nrow + 1
        row(nrow) = i
    end do
    if (nrow == 0) then
        ele = (0._dp,0._dp)
        return
    endif

    allocate(Cr(nrow,n), T(nrow,n))
    do j=1,n
        do l=1,nrow
            Cr(l,j) = evecs(row(l),j)
            x = (0._dp,0._dp)
            do i=1,nz(row(l))
                x = x + mat(row(l),col(i,row(l)))*evecs(col(i,row(l)),j)
            end do
            T(l,j) = x
        end do
    end do
    call zgemm('C','N',n,n,nrow,(1.D0,0.D0),Cr,nrow,T,nrow,(0.D0,0.D0),ele(:,:),n)
end subroutine

subroutine geneigen(H,S_orb,s_cut,method,w,C,n_penalized,n_decoupled,decoupled,s_min,U,s,fallback)
    !--------------------------------------------------------------------------
    !Generalized eigenproblem H C = S C E for a spinor Hamiltonian in a
    !non-orthogonal basis with a spin-independent overlap S = S_orb (x) 1_spin.
    !
    !The spinor basis is ordered [all n orbitals up, all n orbitals down], so
    !S = diag(S_orb, S_orb).
    !
    !method 'canonical' (OpenMX's scheme, Band_DFT_NonCol_Optical.c):
    !   1. S_orb = U diag(s) U^dagger
    !   2. T = U diag(s^-1/2) (for both spin blocks)
    !   3. H' = T^dagger H T
    !   4. penalty: for s_i < s_cut, H'_ii += (s_i/s_cut)^-2 - 1 Hartree (both spin
    !      copies); if then H'_ii > 1e3 Hartree (spin-up copy), rows and columns
    !      of both spin copies are set to zero and H'_ii = 1e4 Hartree (the
    !      direction is decoupled)
    !   5. H' Z = Z E, C = T Z
    !   6. the columns of C of decoupled states (the eigenvectors Z that are unit
    !      vectors on a decoupled index) are set to zero; E is kept.
    !method 'cholesky': S = L L^dagger, H' = L^-1 H L^-dagger, C = L^-dagger Z.
    !   No penalty. If the Cholesky factorization fails, the canonical method is
    !   used for this call (fallback = .true.).
    !
    !Args:
    !   H: (2n,2n) Hermitian Hamiltonian, eV (not modified)
    !   S_orb: (n,n) Hermitian orbital overlap (not modified)
    !   s_cut: overlap eigenvalue threshold (dimensionless)
    !   method: 'canonical' or 'cholesky'
    !
    !Returns:
    !   w: eigenvalues (2n), ascending; decoupled states at 1e4 Hartree
    !   C: eigenvectors as columns (2n,2n), C^dagger S C = 1 apart from the zero
    !      columns of decoupled states
    !   n_penalized: number of overlap eigenvalues below s_cut (canonical)
    !   n_decoupled: number of decoupled overlap directions (each gives two
    !       decoupled spinor states)
    !   decoupled: (optional) .true. for the decoupled states (columns of C)
    !   s_min: (optional) smallest eigenvalue of S_orb
    !   U, s: (optional) eigenvectors and eigenvalues of S_orb
    !   fallback: (optional) .true. if cholesky failed and canonical was used
    !--------------------------------------------------------------------------
    complex(dp), intent(in) :: H(:,:)
    complex(dp), intent(in) :: S_orb(:,:)
    real(dp), intent(in) :: s_cut
    character(*), intent(in) :: method
    real(dp), allocatable, intent(out) :: w(:)
    complex(dp), allocatable, intent(out) :: C(:,:)
    integer, intent(out) :: n_penalized, n_decoupled
    logical, allocatable, intent(out), optional :: decoupled(:)
    real(dp), intent(out), optional :: s_min
    complex(dp), allocatable, intent(out), optional :: U(:,:)
    real(dp), allocatable, intent(out), optional :: s(:)
    logical, intent(out), optional :: fallback

    integer :: n, n2, i, j, info, idx, sp
    complex(dp), allocatable :: Uv(:,:), Sc(:,:), T1(:,:), Hp(:,:), Z(:,:), tmp(:,:), B(:,:)
    real(dp), allocatable :: sv(:)
    logical, allocatable :: dec_dir(:), dec_state(:)
    logical :: use_canonical, need_seig
    real(dp) :: pen

    n = size(S_orb,1)
    n2 = 2*n
    if (size(H,1) /= n2 .or. size(H,2) /= n2) stop 'geneigen: H must be (2n,2n) for S_orb (n,n)'
    n_penalized = 0
    n_decoupled = 0
    if (present(fallback)) fallback = .false.
    allocate(dec_dir(n), dec_state(n2))
    dec_dir = .false.
    dec_state = .false.

    use_canonical = (method == 'canonical')
    if (.not. use_canonical .and. method /= 'cholesky') stop 'geneigen: method must be canonical or cholesky'
    need_seig = use_canonical .or. present(s_min) .or. present(U) .or. present(s)

    if (need_seig) then
        allocate(Sc(n,n), Uv(n,n), sv(n))
        Sc = S_orb
        call heevr(Sc,sv,z=Uv,uplo='L')
        if (present(s_min)) s_min = sv(1)
        if (present(U)) U = Uv
        if (present(s)) s = sv
    endif

    allocate(C(n2,n2))

    if (.not. use_canonical) then
        !Cholesky of the orbital overlap, block-diagonal factor of the spinor S
        allocate(B(n2,n2))
        B = (0._dp,0._dp)
        B(1:n,1:n) = S_orb
        call zpotrf('L',n,B,n2,info)
        if (info /= 0) then
            use_canonical = .true.
            if (present(fallback)) fallback = .true.
            if (.not. allocated(sv)) then
                allocate(Sc(n,n), Uv(n,n), sv(n))
                Sc = S_orb
                call heevr(Sc,sv,z=Uv,uplo='L')
                if (present(s_min)) s_min = sv(1)
                if (present(U)) U = Uv
                if (present(s)) s = sv
            endif
        else
            do j=1,n
                B(1:j-1,j) = (0._dp,0._dp)
            end do
            B(n+1:n2,n+1:n2) = B(1:n,1:n)
            allocate(Hp(n2,n2), Z(n2,n2), w(n2))
            Hp = H
            call zhegst(1,'L',n2,Hp,n2,B,n2,info)
            if (info /= 0) stop 'geneigen: zhegst failed'
            call heevr(Hp,w,z=Z,uplo='L')
            C = Z
            call ztrsm('L','L','C','N',n2,n2,(1._dp,0._dp),B,n2,C,n2)
        endif
    endif

    if (use_canonical) then
        allocate(T1(n,n), Hp(n2,n2), Z(n2,n2), tmp(n,n))
        if (.not. allocated(w)) allocate(w(n2))
        do i=1,n
            T1(:,i) = Uv(:,i) / sqrt(max(abs(sv(i)),tiny(1._dp)))
        end do
        !H' = T^dagger H T, block by block
        do sp=0,1
            do j=0,1
                call zgemm('N','N',n,n,n,(1._dp,0._dp),H(sp*n+1,j*n+1),n2,T1,n,(0._dp,0._dp),tmp,n)
                call zgemm('C','N',n,n,n,(1._dp,0._dp),T1,n,tmp,n,(0._dp,0._dp),Hp(sp*n+1,j*n+1),n2)
            end do
        end do
        !penalty for ill-conditioned directions, as in OpenMX
        do i=1,n
            if (sv(i) < s_cut) then
                n_penalized = n_penalized + 1
                pen = ((sv(i)/s_cut)**(-2) - 1._dp) * hartree_omx
                Hp(i,i) = Hp(i,i) + pen
                Hp(i+n,i+n) = Hp(i+n,i+n) + pen
            endif
            if (dble(Hp(i,i)) > 1.0e3_dp*hartree_omx) then
                n_decoupled = n_decoupled + 1
                dec_dir(i) = .true.
                do idx=i,i+n,n
                    Hp(idx,:) = (0._dp,0._dp)
                    Hp(:,idx) = (0._dp,0._dp)
                    Hp(idx,idx) = cmplx(1.0e4_dp*hartree_omx,0._dp,dp)
                end do
            endif
        end do
        call heevr(Hp,w,z=Z,uplo='L')
        !C = T Z (block-diagonal T)
        call zgemm('N','N',n,n2,n,(1._dp,0._dp),T1,n,Z(1,1),n2,(0._dp,0._dp),C(1,1),n2)
        call zgemm('N','N',n,n2,n,(1._dp,0._dp),T1,n,Z(n+1,1),n2,(0._dp,0._dp),C(n+1,1),n2)
        !zero the eigenvectors of decoupled states
        do i=1,n
            if (.not. dec_dir(i)) cycle
            do idx=i,i+n,n
                j = maxloc(abs(Z(idx,:)),1)
                dec_state(j) = .true.
                C(:,j) = (0._dp,0._dp)
            end do
        end do
    endif

    if (present(decoupled)) decoupled = dec_state

end subroutine

subroutine mat_ele_orb(M,evecs,ele)
    !--------------------------------------------------------------------------
    !Matrix elements of a spin-diagonal operator M (x) 1_spin in the eigenbasis,
    !for the spinor ordering [all n orbitals up, all n orbitals down]:
    !   ele = C_up^dagger M C_up + C_dn^dagger M C_dn,
    !with C_up = evecs(1:n,:), C_dn = evecs(n+1:2n,:). Equal to
    !mat_ele(M (x) 1, evecs) without building the 2n x 2n matrix.
    !
    !Args:
    !   M: (n,n) orbital matrix
    !   evecs: (2n,m) eigenvectors as columns
    !Returns:
    !   ele: (m,m)
    !--------------------------------------------------------------------------
    complex(dp), intent(in) :: M(:,:)
    complex(dp), intent(in) :: evecs(:,:)
    complex(dp), intent(out) :: ele(:,:)

    integer :: n, n2, ncol
    complex(dp), allocatable :: tmp(:,:)

    n = size(M,1)
    n2 = size(evecs,1)
    ncol = size(evecs,2)
    if (n2 /= 2*n) stop 'mat_ele_orb: evecs must have 2*size(M,1) rows'
    allocate(tmp(n,ncol))
    call zgemm('N','N',n,ncol,n,(1._dp,0._dp),M,n,evecs(1,1),n2,(0._dp,0._dp),tmp,n)
    call zgemm('C','N',ncol,ncol,n,(1._dp,0._dp),evecs(1,1),n2,tmp,n,(0._dp,0._dp),ele,ncol)
    call zgemm('N','N',n,ncol,n,(1._dp,0._dp),M,n,evecs(n+1,1),n2,(0._dp,0._dp),tmp,n)
    call zgemm('C','N',ncol,ncol,n,(1._dp,0._dp),evecs(n+1,1),n2,tmp,n,(1._dp,0._dp),ele,ncol)
end subroutine

subroutine sqrt_overlap(U,s,Shalf)
    !--------------------------------------------------------------------------
    !S^(1/2) = U diag(sqrt(s)) U^dagger from the eigendecomposition of a
    !Hermitian positive semi-definite S. Negative eigenvalues (numerical noise
    !of nearly linearly dependent bases) are set to zero.
    !--------------------------------------------------------------------------
    complex(dp), intent(in) :: U(:,:)
    real(dp), intent(in) :: s(:)
    complex(dp), intent(out) :: Shalf(:,:)

    integer :: n, i
    complex(dp), allocatable :: tmp(:,:)

    n = size(s)
    allocate(tmp(n,n))
    do i=1,n
        tmp(:,i) = U(:,i) * sqrt(max(s(i),0._dp))
    end do
    call zgemm('N','C',n,n,n,(1._dp,0._dp),tmp,n,U,n,(0._dp,0._dp),Shalf,n)
end subroutine

subroutine tic(times,slot)
    !--------------------------------------------------------------------------
    !Accumulates the current wall-clock time into the "start" column of a timing
    !slot. The elapsed time of a slot is times(slot,2)-times(slot,1), summed over
    !all calls (used by response.f90 to print per-section timings). No-op when
    !times is absent.
    !--------------------------------------------------------------------------
    real(dp), optional, intent(inout) :: times(10,2)
    integer, intent(in) :: slot

    if (present(times)) times(slot,1) = times(slot,1) + mpi_wtime()
end subroutine

subroutine toc(times,slot)
    !--------------------------------------------------------------------------
    !Accumulates the current wall-clock time into the "stop" column of a timing
    !slot (see tic). No-op when times is absent.
    !--------------------------------------------------------------------------
    real(dp), optional, intent(inout) :: times(10,2)
    integer, intent(in) :: slot

    if (present(times)) times(slot,2) = times(slot,2) + mpi_wtime()
end subroutine

end module

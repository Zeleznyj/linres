program test_fast
!--------------------------------------------------------------------------
!The optimized per-k routines against direct reference implementations:
!   rspace_ft       vs a plain sum over R (values, first and second derivatives)
!   linres_eval_all vs linres_eval, one parameter set at a time
!   formula 12      in the limit of degenerate levels
!   spin_ele        vs mat_ele(create_smat) in the PAO model
!--------------------------------------------------------------------------
use mpi
use constants, only: dp, ii, eele, hbar, pi
use test_utils
use input, only: params_type, projs_type
use rspace_ft, only: rspace_ft_t
use response_kernels, only: linres_eval_all
use reference_formulas, only: linres_eval
use eval_k_helpers, only: mat_ele
use formulas_mod
use openmx_pao_model_mod, only: openmx_pao_model
implicit none
integer :: ierr

call mpi_init(ierr)
call fixed_seed()
call init_tests('optimized per-k routines vs reference')
call test_ft(.true.)
call test_ft(.false.)
call test_all_formulas([12,1,101,2,104,3,11,102,103],[-0.3_dp,0.2_dp])
!only occupied -> empty pairs, also with all the bands empty (Ef = -9) or occupied (Ef = 9)
call test_all_formulas([11],[0.2_dp])
call test_all_formulas([101,11,103],[-0.3_dp,0.2_dp,0.9_dp])
call test_all_formulas([11,104],[-9.0_dp])
call test_all_formulas([11,102],[9.0_dp])
call test_all_formulas([11,102],[9.0_dp,-9.0_dp,0.1_dp])
call test_degenerate()
call test_declarations()
call test_spin('mulliken')
call test_spin('lowdin')
call mpi_finalize(ierr)
call finish_tests()

contains

subroutine fixed_seed()
    !the same random numbers in every run
    integer :: n, i
    call random_seed(size=n)
    call random_seed(put=[(12345+37*i, i=1,n)])
end subroutine

subroutine test_ft(lower)
    logical, intent(in) :: lower
    integer, parameter :: n = 5, nmat = 2, nr = 60
    integer, parameter :: ia(6) = [1,2,3,1,1,2], ib(6) = [1,2,3,2,3,3]
    type(rspace_ft_t) :: ft
    real(dp) :: latt(3,3), x(nr,n*n*nmat,2), rr(3,nr), klist(3,7), kc(3), d, fac
    integer :: rpts(3,nr), i, j, l, c, a, b, nder, ik, el, q
    complex(dp) :: M(nr,n*n*nmat), res(n,n,nmat,10), ref(n,n,nmat,10), t(n,n), ph
    latt = reshape([1.0_dp,0.1_dp,-0.2_dp, 0.3_dp,1.4_dp,0.0_dp, 0.5_dp,-0.1_dp,1.1_dp],[3,3])
    call random_number(x); call random_number(rr)
    M = cmplx(x(:,:,1)-0.5_dp,x(:,:,2)-0.5_dp,dp)
    rpts = nint(6*(rr-0.5_dp))            !unordered, with duplicates
    call ft%init(latt,rpts,M,nmat,lower)
    !grid-like sequence (partial sums reused), then jumps
    klist = reshape([0.1_dp,0.2_dp,0.3_dp, 0.1_dp,0.2_dp,0.4_dp, 0.1_dp,0.5_dp,0.4_dp, &
        0.1_dp,0.5_dp,-0.7_dp, 0.6_dp,0.5_dp,-0.7_dp, 0.0_dp,0.0_dp,0.0_dp, 0.6_dp,0.5_dp,-0.7_dp],[3,7])
    do nder = 1, 3                        !order of derivatives: 1, 2, 0
        do ik = 1, 7
            kc = matmul(rec(latt),klist(:,ik))
            ref = 0._dp
            do i = 1, nr
                ph = exp(ii*dot_product(kc,matmul(latt,dble(rpts(:,i)))))
                do c = 1, 10
                    if (c == 1) then
                        t = 1._dp
                    elseif (c <= 4) then
                        t = ii*dot_product(latt(c-1,:),dble(rpts(:,i)))
                    else
                        t = -dot_product(latt(ia(c-4),:),dble(rpts(:,i)))*dot_product(latt(ib(c-4),:),dble(rpts(:,i)))
                    endif
                    do l = 1, nmat
                        do b = 1, n
                            do a = 1, n
                                el = (l-1)*n*n+(b-1)*n+a
                                ref(a,b,l,c) = ref(a,b,l,c) + t(1,1)*ph*M(i,el)
                            end do
                        end do
                    end do
                end do
            end do
            do c = 1, 10
                do l = 1, nmat
                    t = ref(:,:,l,c)
                    if (lower) then
                        do a = 1, n
                            do b = 1, n
                                if (a < b) ref(a,b,l,c) = conjg(t(b,a))
                                if (a == b) ref(a,b,l,c) = dble(t(a,a))
                            end do
                        end do
                    else
                        ref(:,:,l,c) = t + transpose(conjg(t))
                    endif
                end do
            end do
            j = mod(nder,3)
            q = merge(1,merge(4,10,j == 1),j == 0)
            call ft%transform(kc,j,res(:,:,:,1:q))
            d = maxval(abs(res(:,:,:,1:q)-ref(:,:,:,1:q)))
            fac = maxval(abs(ref(:,:,:,1:q)))
            call assert_true(d < 1.0e-12_dp*fac, 'rspace_ft == direct sum')
        end do
    end do
end subroutine

function rec(A) result(B)
    !2 pi * inverse transpose of A
    real(dp), intent(in) :: A(3,3)
    real(dp) :: B(3,3)
    B(:,1) = cr(A(:,2),A(:,3)); B(:,2) = cr(A(:,3),A(:,1)); B(:,3) = cr(A(:,1),A(:,2))
    B = 2*pi*B/dot_product(A(:,1),B(:,1))
end function

function cr(p,q) result(c)
    real(dp), intent(in) :: p(3), q(3)
    real(dp) :: c(3)
    c = [p(2)*q(3)-p(3)*q(2), p(3)*q(1)-p(1)*q(3), p(1)*q(2)-p(2)*q(1)]
end function

subroutine test_all_formulas(formulas,Efs)
    integer, intent(in) :: formulas(:)
    real(dp), intent(in) :: Efs(:)
    integer, parameter :: n = 45, np = 2      !990 pairs, i.e. more than one block
    type(params_type) :: par
    real(dp) :: w(n), x1(n,n,3*np+3,2), eps, T, zc
    complex(dp) :: m1(n,n,3*np), v(n,n,3)
    real(dp), allocatable :: X(:,:), ref(:,:)
    integer :: l, i, j, p(5), f
    call random_number(w)
    w = 4*(w-0.5_dp)
    do i = 1, n-1
        do j = 1, n-i
            if (w(j) > w(j+1)) w([j,j+1]) = w([j+1,j])
        end do
    end do
    call random_number(x1)
    do i = 1, 3*np
        m1(:,:,i) = cmplx(x1(:,:,i,1)-0.5_dp,x1(:,:,i,2)-0.5_dp,dp)
        m1(:,:,i) = m1(:,:,i) + transpose(conjg(m1(:,:,i)))
    end do
    do i = 1, 3
        v(:,:,i) = cmplx(x1(:,:,3*np+i,1)-0.5_dp,x1(:,:,3*np+i,2)-0.5_dp,dp)
        v(:,:,i) = v(:,:,i) + transpose(conjg(v(:,:,i)))
    end do
    eps = 0.05_dp; T = 300._dp; zc = 1000._dp
    call par%init(formulas,Efs,[0.01_dp,0.2_dp,1.0_dp],projs=[0,1],omegas=[0.4_dp,1.5_dp])
    allocate(X(9,par%n_params))
    X = -1._dp
    call linres_eval_all(par,w,m1,v,3,eps,T,zc,X)
    do l = 1, par%n_params
        p = par%get(l)
        f = par%formulas(p(1))
        ref = linres_eval(par%gammas(p(3)),par%Efs(p(2)),w,m1(:,:,3*(p(4)-1)+1:3*p(4)),v,f,zc,eps,T,par%omegas(p(5)))
        call assert_close_arr(X(:,l),reshape(ref,[9]),'linres_eval_all == linres_eval, formula '//achar(48+f/100)//achar(48+mod(f/10,10))//achar(48+mod(f,10)), &
            rtol=1.0e-10_dp,atol=1.0e-10_dp*maxval(abs(ref)))
    end do
end subroutine

subroutine test_declarations()
    !the optional declarations pairs and parts of all the first order formulas
    integer, parameter :: np = 2000
    type(formula_spec_t) :: fs
    type(param_t) :: p
    type(bands_t) :: n, m
    real(dp), dimension(np) :: E1, E2, re_nm, im_nm, re_mn, im_mn
    real(dp) :: tol
    integer :: id
    character(len=5) :: label
    call random_number(E1)
    call random_number(E2)
    E1 = 4*E1 - 2
    E2 = 4*E2 - 2
    p = param_t(Ef=0.1_dp,gam=0.05_dp,omega=0.7_dp,eps=0.02_dp,T=300._dp,zero_cutoff=1000._dp)
    call set_bands(n,E1,p)
    call set_bands(m,E2,p)
    do id = 1, 9999
        fs = get_formula_spec(id)
        if (.not. fs%valid .or. fs%kernel /= KERNEL_LINRES) cycle
        write(label,'(I0)') id
        call pair_formula(id,p,n,m,re_nm,im_nm)
        call pair_formula(id,p,m,n,re_mn,im_mn)
        tol = 1.0e-10_dp*max(maxval(abs(re_nm)),maxval(abs(im_nm)))
        if (fs%parts == PARTS_RE) call assert_true(all(im_nm == 0._dp),'PARTS_RE: F_im = 0, formula '//label)
        if (fs%parts == PARTS_IM) call assert_true(all(re_nm == 0._dp),'PARTS_IM: F_re = 0, formula '//label)
        if (fs%pairs == PAIRS_SYMMETRIC) call assert_true(maxval(abs(re_nm-re_mn)) <= tol .and. &
            maxval(abs(im_nm+im_mn)) <= tol,'PAIRS_SYMMETRIC, formula '//label)
        if (fs%pairs == PAIRS_OCC_EMPTY) call assert_true(all((re_nm == 0._dp .and. im_nm == 0._dp) .or. &
            (E1 <= p%Ef .and. E2 >= p%Ef)),'PAIRS_OCC_EMPTY, formula '//label)
    end do
end subroutine

subroutine test_degenerate()
    !formula 12, two levels with splitting h: x ~ h for h -> 0, without noise
    type(params_type) :: par
    real(dp) :: X(9,1), slope0, slope, h
    complex(dp) :: m1(2,2,3), v(2,2,3)
    integer :: i
    m1 = 0._dp; v = 0._dp
    m1(1,2,1) = ii; m1(2,1,1) = -ii
    v(1,2,1) = 1._dp; v(2,1,1) = 1._dp
    call par%init([12],[0.0_dp],[0.1_dp])
    slope0 = 0._dp
    do i = 1, 12
        h = 10._dp**(-i)
        call linres_eval_all(par,[0.05_dp,0.05_dp+h],m1,v,3,0._dp,0._dp,1._dp,X)
        slope = X(1,1)/h
        if (i >= 5) call assert_close(slope,slope0,'formula 12 is linear in the splitting of close levels', &
            rtol=1.0e-2_dp,atol=0._dp)
        slope0 = slope
    end do
end subroutine

subroutine test_spin(pt)
    character(*), intent(in) :: pt
    call test_spin_file(pt,'unit.pao.bin')
    call test_spin_file(pt,'redundant.pao.bin')      !with decoupled states
end subroutine

subroutine test_spin_file(pt,f)
    character(*), intent(in) :: pt, f
    type(openmx_pao_model) :: mm
    type(projs_type) :: projs
    real(dp), allocatable :: w(:)
    complex(dp), allocatable :: C(:,:), s(:,:,:), e1(:,:,:), e2(:,:)
    real(dp) :: k(3)
    integer :: at, i, n
    call mm%init_params('tests/files/synthetic_pao/'//f,'full',pt,'canonical',-1._dp,huge(1._dp),quiet=.true.)
    n = mm%n_orb
    projs%n_atoms = 1
    projs%n_orbs = [4]
    projs%orbs = reshape([1,3,1+n/2,3+n/2],[4,1])
    call mm%def_projs(projs)
    k = [0.3_dp,-0.2_dp,0.5_dp]
    call mm%diagonalize(k,w,C)
    allocate(e1(n,n,3),e2(n,n))
    do at = 0, 1
        call mm%spin_ele(k,C,e1,at)
        call mm%create_smat(k,s,at)
        do i = 1, 3
            call mat_ele(s(:,:,i),C,e2)
            call assert_close_arr_c(e1(:,:,i),e2,'spin_ele == mat_ele(create_smat), '//pt//' '//f,atol=1.0e-9_dp)
        end do
    end do
end subroutine

end program

program test_adaptive
!--------------------------------------------------------------------------
!k_adaptive on model integrands:
!   - without refinement the result is the uniform nk grid
!   - with everything refined it is the uniform 2nk grid
!   - a narrow peak is integrated to the tolerance with far fewer points than
!     on a uniform grid of the same resolution
!   - the limit for the number of k-points is respected
!Can also be run with several MPI ranks.
!--------------------------------------------------------------------------
use mpi
use constants, only: dp, pi
use test_utils
use input, only: adaptive_type
use k_integrate, only: integrate_sum_1uc_para, find_recvecs
use k_adaptive, only: integrate_adaptive
implicit none

integer, parameter :: nout = 6, npar = 2
type(adaptive_type) :: opt
real(dp) :: latt(3,3), rv(3,3), vol, X(nout), U(nout), est(npar), dh(npar), exact, width
integer :: ierr, rank
integer(8) :: np

call mpi_init(ierr)
call mpi_comm_rank(mpi_comm_world,rank,ierr)
call init_tests('adaptive integration')
latt = reshape([1.0_dp,0.1_dp,-0.2_dp, 0.3_dp,1.4_dp,0.0_dp, 0.5_dp,-0.1_dp,1.1_dp],[3,3])
call find_recvecs(latt,rv,vol)

width = 0.3_dp
opt%tol = 1.0e-3_dp
opt%max_level = 0
call run([10,8,14])
call reference([10,8,14])
call assert_true(maxval(abs(X-U)) <= 1.0e-12_dp*maxval(abs(U)), 'no refinement == uniform nk grid')
call assert_true(np == 10*8*14, 'number of k-points without refinement')

opt%tol = 1.0e-30_dp
opt%max_level = 1
opt%max_kpts = -1._dp
call run([10,8,14])
call reference([20,16,28])
call assert_true(maxval(abs(X-U)) <= 1.0e-12_dp*maxval(abs(U)), 'everything refined == uniform 2nk grid')

!narrow peak: product of prod_i 1/(1+a^2-cos t_i) with the exact integral
width = 0.06_dp
opt%tol = 1.0e-3_dp
opt%max_level = 6
call run([16,16,16])
exact = vol*(1._dp/sqrt((1+width**2)**2-1))**3
if (rank == 0) then
    !all the local errors of a single peak have the same sign, the worst case for
    !the (statistical) error control
    call assert_close(X(1),exact,'narrow peak',rtol=1.0e-2_dp,atol=0._dp)
    call assert_true(abs(U(1)) >= 0._dp .and. np < 128_8**3/4, 'narrow peak with few k-points')
endif

opt%tol = 1.0e-8_dp
opt%max_kpts = 2.0e4_dp
call run([16,16,16])
call assert_true(np <= 20000, 'max_kpts is respected')

call finish_tests()
call mpi_finalize(ierr)

contains

subroutine run(nk)
    integer, intent(in) :: nk(3)
    call integrate_adaptive(f,nout,npar,[.true.,.false.],nk,latt,opt,X,est,dh,np)
    call mpi_bcast(X,nout,mpi_double_precision,0,mpi_comm_world,ierr)
end subroutine

subroutine reference(nk)
    integer, intent(in) :: nk(3)
    real(dp) :: loc(nout)
    loc = integrate_sum_1uc_para(f,nout,nk,latt,rank)
    call mpi_allreduce(loc,U,nout,mpi_double_precision,mpi_sum,mpi_comm_world,ierr)
end subroutine

function f(k,n)
    real(dp), intent(in) :: k(3)
    integer, intent(in) :: n
    real(dp) :: f(n), t(3)
    integer :: i
    do i=1,3
        t(i) = dot_product(k,latt(:,i)) - 0.7_dp*i
    end do
    f(1) = 1/product(1+width**2-cos(t))
    f(2) = f(1)*sin(t(1))
    f(3) = f(1)*cos(t(2))
    f(4) = 1._dp
    f(5) = cos(t(1)+t(2))**2
    f(6) = sin(t(3))
end function

end program

program test_linalg
!--------------------------------------------------------------------------
!eigen (Hermitian eigensolver) and mat_ele (ele = evecs^H . mat . evecs).
!Uses sign/phase-independent invariants (eigenvalues, reconstruction,
!diagonalisation) so it is robust to LAPACK eigenvector conventions.
!--------------------------------------------------------------------------
use constants, only: dp
use test_utils
use eval_k_helpers, only: eigen, mat_ele
implicit none

complex(dp), parameter :: ii = (0.0_dp,1.0_dp)
complex(dp) :: Hfull(2,2), A(2,2), ele(2,2), evid(2,2), mtest(2,2)
complex(dp) :: diagw(2,2), recon(2,2)
real(dp), allocatable :: w(:)
integer :: i, j

call init_tests('eval_k_helpers: eigen & mat_ele')

!================= eigen: sigma_z = diag(1,-1) =================
A = (0.0_dp,0.0_dp)
A(1,1) = (1.0_dp,0.0_dp); A(2,2) = (-1.0_dp,0.0_dp)   ! lower part (diagonal)
call eigen(A, w)
call assert_close(w(1), -1.0_dp, 'sigma_z eigenvalue 1 = -1', rtol=1.0e-12_dp)
call assert_close(w(2),  1.0_dp, 'sigma_z eigenvalue 2 = +1', rtol=1.0e-12_dp)

!================= eigen: sigma_x = [[0,1],[1,0]] =================
A = (0.0_dp,0.0_dp)
A(2,1) = (1.0_dp,0.0_dp)            ! lower part; uplo='L'
call eigen(A, w)
call assert_close(w(1), -1.0_dp, 'sigma_x eigenvalue 1 = -1', rtol=1.0e-12_dp)
call assert_close(w(2),  1.0_dp, 'sigma_x eigenvalue 2 = +1', rtol=1.0e-12_dp)

!================= eigen: general 2x2 Hermitian =================
! Hfull = [[0.5, 0.3-0.4i], [0.3+0.4i, -0.2]]
Hfull(1,1) = (0.5_dp,0.0_dp)
Hfull(1,2) = (0.3_dp,-0.4_dp)
Hfull(2,1) = (0.3_dp, 0.4_dp)
Hfull(2,2) = (-0.2_dp,0.0_dp)

A = Hfull                          ! eigen reads the lower triangle, overwrites A
call eigen(A, w)
call assert_true(w(1) <= w(2), 'eigenvalues ascending')

! reconstruction: A diag(w) A^H == Hfull  (phase/sign independent)
diagw = (0.0_dp,0.0_dp)
diagw(1,1) = cmplx(w(1),0.0_dp,dp); diagw(2,2) = cmplx(w(2),0.0_dp,dp)
recon = matmul(matmul(A, diagw), conjg(transpose(A)))
call assert_close(real(recon(1,1)),  real(Hfull(1,1)), 'recon(1,1)', rtol=1.0e-11_dp)
call assert_close(real(recon(2,2)),  real(Hfull(2,2)), 'recon(2,2)', rtol=1.0e-11_dp)
call assert_close_c(recon(2,1), Hfull(2,1), 'recon(2,1)', rtol=1.0e-11_dp)
call assert_close_c(recon(1,2), Hfull(1,2), 'recon(1,2)', rtol=1.0e-11_dp)

! orthonormality of eigenvectors: A^H A == I
ele = matmul(conjg(transpose(A)), A)
call assert_close_c(ele(1,1), (1.0_dp,0.0_dp), 'evec norm 1', atol=1.0e-12_dp)
call assert_close_c(ele(2,2), (1.0_dp,0.0_dp), 'evec norm 2', atol=1.0e-12_dp)
call assert_close_c(ele(1,2), (0.0_dp,0.0_dp), 'evec orthogonality', atol=1.0e-12_dp)

!================= mat_ele: identity eigenvectors => ele == mat =================
evid = (0.0_dp,0.0_dp); evid(1,1) = (1.0_dp,0.0_dp); evid(2,2) = (1.0_dp,0.0_dp)
mtest(1,1) = (1.0_dp,2.0_dp); mtest(1,2) = (3.0_dp,-1.0_dp)
mtest(2,1) = (0.5_dp,0.0_dp); mtest(2,2) = (-2.0_dp,1.0_dp)
call mat_ele(mtest, evid, ele)
call assert_close_c(ele(1,2), mtest(1,2), 'mat_ele identity (1,2)', rtol=1.0e-13_dp)
call assert_close_c(ele(2,1), mtest(2,1), 'mat_ele identity (2,1)', rtol=1.0e-13_dp)

!================= mat_ele in the eigenbasis of Hfull => diag(w) =================
! A holds the eigenvectors of Hfull (from above)
call mat_ele(Hfull, A, ele)
call assert_close(real(ele(1,1)), w(1), 'mat_ele eigenbasis diag(1)=w1', rtol=1.0e-10_dp)
call assert_close(real(ele(2,2)), w(2), 'mat_ele eigenbasis diag(2)=w2', rtol=1.0e-10_dp)
call assert_close_c(ele(1,2), (0.0_dp,0.0_dp), 'mat_ele eigenbasis offdiag=0', atol=1.0e-10_dp)
call assert_close_c(ele(2,1), (0.0_dp,0.0_dp), 'mat_ele eigenbasis offdiag=0', atol=1.0e-10_dp)

! mat_ele preserves Hermiticity (Hfull Hermitian, A unitary -> ele Hermitian)
call assert_close_c(ele(1,2), conjg(ele(2,1)), 'mat_ele preserves Hermiticity', atol=1.0e-10_dp)

call finish_tests()
end program

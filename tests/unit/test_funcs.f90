program test_funcs
!--------------------------------------------------------------------------
!Pure helper functions: Fermi-Dirac derivatives and the operator-frame
!rotation. Checked against analytic values and convention-independent
!invariants (symmetry, normalisation, norm preservation).
!--------------------------------------------------------------------------
use constants, only: dp, kB
use test_utils
use fermi_dirac, only: Fermi_Dirac_d1, Fermi_Dirac_d2
use funcs, only: rotate_matrix_vector_axis
implicit none

real(dp) :: T, Ef, kT, d, x, h, fd
real(dp) :: xax(3), yax(3), zax(3)
complex(dp) :: m(2,2,3), m0(2,2,3)
complex(dp), parameter :: ii = (0.0_dp,1.0_dp)
real(dp) :: norm_before, norm_after
integer :: i

call init_tests('funcs: Fermi-Dirac & rotation')

T = 300.0_dp; Ef = 0.0_dp; kT = kB*T

!---- Fermi_Dirac_d1 ----
call assert_close(Fermi_Dirac_d1(Ef,Ef,T), -0.25_dp/kT, 'd1 at E=Ef = -1/(4kT)', rtol=1.0e-12_dp)
! even in (E-Ef)
call assert_close(Fermi_Dirac_d1(Ef+0.05_dp,Ef,T), Fermi_Dirac_d1(Ef-0.05_dp,Ef,T), 'd1 even', rtol=1.0e-12_dp)
! strictly negative
call assert_true(Fermi_Dirac_d1(Ef+0.02_dp,Ef,T) < 0.0_dp, 'd1 < 0')
call assert_true(Fermi_Dirac_d1(Ef,Ef,T)         < 0.0_dp, 'd1(Ef) < 0')
! tail cutoff (|x| > tres=50) -> exactly 0
call assert_true(Fermi_Dirac_d1(Ef + 100.0_dp*kT, Ef, T) == 0.0_dp, 'd1 tail = 0')
! numeric vs direct formula at x=1
x = 1.0_dp
fd = -1.0_dp/kT * exp(x)/(1.0_dp+exp(x))**2
call assert_close(Fermi_Dirac_d1(Ef + x*kT, Ef, T), fd, 'd1 matches closed form', rtol=1.0e-12_dp)

!---- Fermi_Dirac_d2 ----
call assert_close(Fermi_Dirac_d2(Ef,Ef,T), 0.0_dp, 'd2 at E=Ef = 0', atol=1.0e-10_dp)
! odd in (E-Ef)
call assert_close(Fermi_Dirac_d2(Ef+0.05_dp,Ef,T), -Fermi_Dirac_d2(Ef-0.05_dp,Ef,T), 'd2 odd', rtol=1.0e-10_dp)
! d2 ~ d/dE (d1) by finite difference
h = 1.0e-4_dp
d = (Fermi_Dirac_d1(Ef+0.03_dp+h,Ef,T) - Fermi_Dirac_d1(Ef+0.03_dp-h,Ef,T)) / (2*h)
call assert_close(Fermi_Dirac_d2(Ef+0.03_dp,Ef,T), d, 'd2 = d(d1)/dE', rtol=1.0e-4_dp)

!---- rotate_matrix_vector_axis ----
! Pauli matrices as the operator vector
m0 = (0.0_dp,0.0_dp)
m0(1,2,1) = (1.0_dp,0.0_dp); m0(2,1,1) = (1.0_dp,0.0_dp)   ! sigma_x
m0(1,2,2) = -ii;             m0(2,1,2) = ii                ! sigma_y
m0(1,1,3) = (1.0_dp,0.0_dp); m0(2,2,3) = (-1.0_dp,0.0_dp)  ! sigma_z

! identity frame -> unchanged
m = m0
call rotate_matrix_vector_axis(m, [1.0_dp,0.0_dp,0.0_dp], [0.0_dp,1.0_dp,0.0_dp], [0.0_dp,0.0_dp,1.0_dp])
call assert_close_c(m(1,2,1), m0(1,2,1), 'identity frame keeps sigma_x', rtol=1.0e-14_dp)
call assert_close_c(m(2,1,2), m0(2,1,2), 'identity frame keeps sigma_y', rtol=1.0e-14_dp)

! 90-degree rotation about z: new x=[0,1,0], y=[-1,0,0], z=[0,0,1]
! -> rot1 = mat2 (sigma_y), rot2 = -mat1 (-sigma_x), rot3 = mat3 (sigma_z)
m = m0
xax = [0.0_dp,1.0_dp,0.0_dp]; yax = [-1.0_dp,0.0_dp,0.0_dp]; zax = [0.0_dp,0.0_dp,1.0_dp]
call rotate_matrix_vector_axis(m, xax, yax, zax)
call assert_close_c(m(1,2,1), m0(1,2,2), 'z90: new x = sigma_y', rtol=1.0e-14_dp)
call assert_close_c(m(1,2,2), -m0(1,2,1), 'z90: new y = -sigma_x', rtol=1.0e-14_dp)
call assert_close_c(m(1,1,3), m0(1,1,3), 'z90: new z = sigma_z', rtol=1.0e-14_dp)

! total Frobenius norm preserved under the orthonormal frame
norm_before = 0.0_dp; norm_after = 0.0_dp
do i = 1, 3
    norm_before = norm_before + sum(abs(m0(:,:,i))**2)
    norm_after  = norm_after  + sum(abs(m(:,:,i))**2)
end do
call assert_close(norm_after, norm_before, 'rotation preserves total norm', rtol=1.0e-13_dp)

call finish_tests()
end program

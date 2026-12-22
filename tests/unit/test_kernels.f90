program test_kernels
!--------------------------------------------------------------------------
!Analytic benchmarks for the response kernels on tiny hand-built systems:
!closed-form values, known limits (1/Gamma scaling, interband straddle),
!symmetries, and the 23 = 21 + 22 recursion.
!--------------------------------------------------------------------------
use constants, only: dp, eele, hbar, pi
use test_utils
use fermi_dirac, only: Fermi_Dirac_d1, Fermi_Dirac_d2
use response_kernels, only: boltzmann2_eval
use reference_formulas, only: linres_eval
implicit none

complex(dp), parameter :: ii = (0.0_dp,1.0_dp)
real(dp), parameter :: zc = 1000.0_dp
real(dp) :: w(2), Ef, gam, eps, T, omega, expected, fk
complex(dp) :: m1(2,2,1), m2(2,2,1)
real(dp), allocatable :: x(:,:), x2(:,:)
! boltzmann
complex(dp) :: bm1(2,2,1), vmat(2,2,3), vdk(2,2,3,3)
real(dp) :: curv(2,3,3)
real(dp), allocatable :: b21(:,:,:), b22(:,:,:), b23(:,:,:)
integer :: jj, kk
logical :: ok

call init_tests('response_kernels analytic benchmarks')

Ef = 0.0_dp; gam = 0.1_dp; eps = 0.01_dp; T = 300.0_dp

!================= formula 1 (Drude, ~1/Gamma) =================
! one state exactly at Ef; isolate it by zeroing the other diagonal element
w = [0.0_dp, 5.0_dp]
m1 = (0.0_dp,0.0_dp); m2 = (0.0_dp,0.0_dp)
m1(1,1,1) = (2.0_dp,0.0_dp); m2(1,1,1) = (3.0_dp,0.0_dp)
x = linres_eval(gam, Ef, w, m1, m2, 1, zc, eps=eps)
expected = 2.0_dp*3.0_dp*(-1.0_dp/(eps*pi)) * eele*hbar/(2*gam)
call assert_close(x(1,1), expected, 'formula 1 closed form', rtol=1.0e-10_dp)
! 1/Gamma scaling
x2 = linres_eval(2*gam, Ef, w, m1, m2, 1, zc, eps=eps)
call assert_close(x(1,1)/x2(1,1), 2.0_dp, 'formula 1 scales as 1/Gamma', rtol=1.0e-12_dp)

!================= formula 3 (Fermi-Dirac diagonal) =================
w = [-0.1_dp, 0.1_dp]
m1 = (0.0_dp,0.0_dp); m2 = (0.0_dp,0.0_dp)
m1(1,1,1) = (2.0_dp,0.0_dp); m2(1,1,1) = (3.0_dp,0.0_dp)
m1(2,2,1) = (1.0_dp,0.0_dp); m2(2,2,1) = (-1.0_dp,0.0_dp)
! off-diagonals must NOT matter for formula 3 (diagonal only)
m1(1,2,1) = (7.0_dp,1.0_dp); m2(2,1,1) = (-4.0_dp,2.0_dp)
x = linres_eval(gam, Ef, w, m1, m2, 3, zc, T=T)
expected = ( 2.0_dp*3.0_dp*Fermi_Dirac_d1(w(1),Ef,T) &
           + 1.0_dp*(-1.0_dp)*Fermi_Dirac_d1(w(2),Ef,T) ) * eele*hbar/(2*gam)
call assert_close(x(1,1), expected, 'formula 3 closed form (diagonal only)', rtol=1.0e-10_dp)

!================= formula 11 (interband, needs straddle) =================
! both occupied -> vanishes
w = [-0.2_dp, -0.1_dp]
m1 = (0.0_dp,0.0_dp); m2 = (0.0_dp,0.0_dp)
m1(1,2,1) = ii*5.0_dp; m2(2,1,1) = (4.0_dp,0.0_dp)
x = linres_eval(gam, Ef, w, m1, m2, 11, zc)
call assert_close(x(1,1), 0.0_dp, 'formula 11 vanishes when no straddle', atol=1.0e-30_dp)
! straddling: w1 occupied, w2 empty -> only (n=1,m=2) survives
w = [-0.1_dp, 0.1_dp]
x = linres_eval(gam, Ef, w, m1, m2, 11, zc)
fk = (-(w(1)-w(2))**2 + gam**2) / ((w(1)-w(2))**2 + gam**2)**2
expected = aimag(m1(1,2,1)*m2(2,1,1)) * fk * 2.0_dp * eele*hbar
call assert_close(x(1,1), expected, 'formula 11 closed form', rtol=1.0e-10_dp)

!================= formula 101 (optical, occupied->empty) =================
omega = 0.5_dp
! both occupied -> vanishes
w = [-0.2_dp, -0.1_dp]
m1 = (0.0_dp,0.0_dp); m2 = (0.0_dp,0.0_dp)
m1(1,2,1) = (6.0_dp,0.0_dp); m2(2,1,1) = (2.0_dp,0.0_dp)
x = linres_eval(gam, Ef, w, m1, m2, 101, zc, eps, omega=omega)
call assert_close(x(1,1), 0.0_dp, 'formula 101 vanishes (no occ->empty)', atol=1.0e-30_dp)
! straddle
w = [-0.1_dp, 0.1_dp]
x = linres_eval(gam, Ef, w, m1, m2, 101, zc, eps, omega=omega)
fk = gam / (omega*((omega - w(2) + w(1))**2 + gam**2))
expected = real(m1(1,2,1)*m2(2,1,1)) * fk * (-eele)*hbar
call assert_close(x(1,1), expected, 'formula 101 closed form', rtol=1.0e-10_dp)

!================= boltzmann2 formula 21 + recursion 23 = 21 + 22 =================
w = [0.05_dp, 0.15_dp]
bm1 = (0.0_dp,0.0_dp); vmat = (0.0_dp,0.0_dp); vdk = (0.0_dp,0.0_dp)
bm1(1,1,1) = (2.0_dp,0.0_dp); bm1(2,2,1) = (1.0_dp,0.0_dp)
vmat(1,1,1) = (0.5_dp,0.0_dp); vmat(2,2,1) = (0.3_dp,0.0_dp)
vmat(1,1,2) = (0.2_dp,0.0_dp); vmat(2,2,2) = (0.4_dp,0.0_dp)
vmat(1,1,3) = (0.1_dp,0.0_dp); vmat(2,2,3) = (0.6_dp,0.0_dp)
vmat(1,2,1) = (0.7_dp,0.1_dp); vmat(2,1,1) = (0.7_dp,-0.1_dp)   ! interband for formula 22
vdk(1,1,1,1) = (0.9_dp,0.0_dp); vdk(2,2,1,1) = (0.8_dp,0.0_dp)

b21 = boltzmann2_eval(Ef, w, bm1, vmat, T, 21)
! closed form for (i=1,j=1,k=1): (1/2) sum_n m1*v_j*v_k*f2(w_n) * e^2 (hbar/2)^2
expected = 0.5_dp * ( 2.0_dp*0.5_dp*0.5_dp*Fermi_Dirac_d2(w(1),Ef,T) &
                    + 1.0_dp*0.3_dp*0.3_dp*Fermi_Dirac_d2(w(2),Ef,T) ) &
           * eele**2 * (hbar/2)**2
call assert_close(b21(1,1,1), expected, 'formula 21 closed form', rtol=1.0e-10_dp)
! symmetry in (j,k)
call assert_close(b21(1,1,2), b21(1,2,1), 'formula 21 symmetric in (j,k)', rtol=1.0e-12_dp)

! formula 22 takes the band curvature (as from gen_model%band_curvature):
! curv(n,j,k) = Re vdk(n,n,j,k) + sum_{m/=n} 2 Re(v_nm,j v_mn,k)/(w_n-w_m)
do jj = 1, 3
    do kk = 1, 3
        curv(1,jj,kk) = dble(vdk(1,1,jj,kk)) + 2*dble(vmat(1,2,jj)*vmat(2,1,kk))/(w(1)-w(2))
        curv(2,jj,kk) = dble(vdk(2,2,jj,kk)) + 2*dble(vmat(2,1,jj)*vmat(1,2,kk))/(w(2)-w(1))
    end do
end do
b22 = boltzmann2_eval(Ef, w, bm1, vmat, T, 22, curv)
! closed form for (i=1,j=1,k=1): sum_n m1_nn * curv_n * f1(w_n) * e^2 (hbar/2)^2
expected = ( 2.0_dp*(0.9_dp + 2*0.5_dp/(w(1)-w(2)))*Fermi_Dirac_d1(w(1),Ef,T) &
           + 1.0_dp*(0.8_dp + 2*0.5_dp/(w(2)-w(1)))*Fermi_Dirac_d1(w(2),Ef,T) ) &
           * eele**2 * (hbar/2)**2
call assert_close(b22(1,1,1), expected, 'formula 22 closed form', rtol=1.0e-10_dp, atol=0.0_dp)

! recursion: 23 == 21 + 22
b23 = boltzmann2_eval(Ef, w, bm1, vmat, T, 23, curv)
ok = .true.
do jj = 1, 3
    do kk = 1, 3
        if (abs(b23(1,jj,kk) - (b21(1,jj,kk)+b22(1,jj,kk))) > 1.0e-13_dp*abs(b23(1,jj,kk)) + 1.0e-30_dp) ok = .false.
    end do
end do
call assert_true(ok, 'formula 23 == 21 + 22 (recursion)')

call finish_tests()
end program

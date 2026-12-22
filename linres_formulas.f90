module linres_formulas
!--------------------------------------------------------------------------
!The first order (linear response) formulas.
!
!Every formula is a sum over bands of the matrix elements of the two operators
!(A: the response, v: velocity) times functions of the band energies:
!
!   x_ij = sum_n        Re(z_nn) F_diag(n)
!        + sum_{n/=m} [ Re(z_nm) F_re(n,m) + Im(z_nm) F_im(n,m) ]
!
!   z_nm = <n|A_i|m> <m|v_j|n>
!
!Only the functions F are defined here, including all the prefactors. They are
!written for a general ordered pair (n,m), exactly as in the sum above. The
!matrix elements, the sums and the loops over the parameters are handled by
!linres_eval_all in response_kernels, which does not have to be changed when a
!formula is added.
!
!How to add a formula:
!   1. add a row to get_formula_spec in formula_specs.f90 (leave out `pairs` and
!      `parts` at first; they only make it faster and can be added once the formula
!      is tested)
!   2. add a case with F_re and/or F_im to pair_formula below, and/or a case with
!      F_diag to diagonal_formula if there are terms with n = m
!   3. add the plain double loop to tests/unit/reference_formulas.f90 and the
!      formula number to the list in test_all_formulas (tests/unit/test_fast.f90);
!      `make test` then compares the two
!
!The routines work on many pairs at once: n%E, m%E, F_re, ... are arrays and
!element number p belongs to the pair number p. Expressions can be written as if
!they were scalars; for conditions use merge(value, 0, condition), which is much
!faster than where or if.
!--------------------------------------------------------------------------
use constants
use funcs, only: Fermi_Dirac_d1
implicit none
private
public :: param_t, bands_t, set_bands, diagonal_formula, pair_formula

!one set of parameters
type :: param_t
    real(dp) :: Ef    = 0._dp       !Fermi level (eV)
    real(dp) :: gam   = 0._dp       !broadening Gamma (eV)
    real(dp) :: omega = 0._dp       !frequency (eV)
    real(dp) :: eps   = 0._dp       !width of the delta function in formula 1 (eV)
    real(dp) :: T     = 0._dp       !temperature (K)
    real(dp) :: zero_cutoff = 0._dp !see is_split
end type

!a list of band states
type :: bands_t
    real(dp), allocatable :: E(:)       !energy
    real(dp), allocatable :: L(:)       !1 / ((E-Ef)^2 + gam^2)
    real(dp), allocatable :: theta(:)   !arg(E - Ef - i gam)
end type

contains

subroutine diagonal_formula(formula,p,n,F_diag)
    !--------------------------------------------------------------------------
    !Terms with n = m. Formulas without such terms are not listed.
    !--------------------------------------------------------------------------
    integer, intent(in) :: formula
    type(param_t), intent(in) :: p
    type(bands_t), intent(in) :: n
    real(dp), intent(out) :: F_diag(:)

    integer :: b

    F_diag = 0._dp

    select case (formula)

    !Drude term, the delta function is represented by the Poisson kernel
    case (1)
        F_diag = -eele*hbar/(2*p%gam) * p%eps/pi / ((n%E-p%Ef)**2 + p%eps**2)

    !formula 2 (see pair_formula), the terms with n = m
    case (2)
        F_diag = -eele*hbar/pi * p%gam**2 * n%L**2

    !Drude term with the Fermi-Dirac distribution
    case (3)
        do b=1,size(n%E)
            F_diag(b) = eele*hbar/(2*p%gam) * Fermi_Dirac_d1(n%E(b),p%Ef,p%T)
        end do

    end select
end subroutine

subroutine pair_formula(formula,p,n,m,F_re,F_im)
    !--------------------------------------------------------------------------
    !Terms with n /= m. Formulas without such terms are not listed.
    !--------------------------------------------------------------------------
    integer, intent(in) :: formula
    type(param_t), intent(in) :: p
    type(bands_t), intent(in) :: n, m
    real(dp), intent(out) :: F_re(:), F_im(:)

    !automatic work arrays
    real(dp), dimension(size(F_re)) :: w, g, f1, f2

    F_re = 0._dp
    F_im = 0._dp

    select case (formula)

    !product of two Lorentzians (includes the Drude term)
    case (2)
        F_re = -eele*hbar/pi * p%gam**2 * n%L * m%L

    !interband, intrinsic
    case (11)
        w = n%E - m%E
        F_im = 2*eele*hbar * (p%gam**2 - w**2) / (w**2 + p%gam**2)**2
        F_im = merge(F_im, 0._dp, n%E < p%Ef .and. m%E > p%Ef)

    !interband, full expression with gamma
    case (12)
        F_im = -eele*hbar/(2*pi) * &
            formula_12_bracket(n%E, m%E, n%L, m%L, n%theta, m%theta, p%Ef, p%gam)
        F_im = merge(F_im, 0._dp, is_split(p,n,m))

    !optical conductivity, real part, without the Drude term
    case (101)
        w = n%E - m%E
        F_re = -eele*hbar * p%gam / (p%omega * ((p%omega + w)**2 + p%gam**2))
        F_re = merge(F_re, 0._dp, n%E <= p%Ef .and. m%E > p%Ef)

    !optical conductivity, imaginary part
    case (102)
        w = n%E - m%E
        F_im = -eele*hbar * p%gam / (p%omega * ((p%omega + w)**2 + p%gam**2))
        F_im = merge(F_im, 0._dp, n%E <= p%Ef .and. m%E > p%Ef)

    !as 101 and 102, more precise for low energies and finite gamma
    case (103,104)
        w = n%E - m%E
        g = w / (w**2 + p%gam**2)
        g = merge(g, 0._dp, n%E <= p%Ef .and. m%E > p%Ef .and. is_split(p,n,m))
        f1 = g / ((p%omega - w)**2 + p%gam**2)
        f2 = g / ((p%omega + w)**2 + p%gam**2)
        if (formula == 103) then
            F_re = eele*hbar * p%gam * (f1 + f2)
            F_im = eele*hbar * ((p%omega - w)*f1 - (p%omega + w)*f2)
        else
            F_re = eele*hbar * ((p%omega - w)*f1 + (p%omega + w)*f2)
            F_im = -eele*hbar * p%gam * (f1 - f2)
        endif

    end select
end subroutine

elemental function formula_12_bracket(E_n,E_m,L_n,L_m,theta_n,theta_m,Ef,gam) result(F)
    !--------------------------------------------------------------------------
    !Formula 12 in its usual form is
    !
    !   f  = gam (E_m-E_n) / [ ((Ef-E_n)^2+gam^2) ((Ef-E_m)^2+gam^2) ]
    !   f2 = 2 gam / [ (E_n-E_m) ((Ef-E_m)^2+gam^2) ]
    !   f3 = 2 / (E_n-E_m)^2 Im ln[ (E_m-Ef-i gam) / (E_n-Ef-i gam) ]
    !
    !f and f3 are antisymmetric in n <-> m. Im(z_nm) is also antisymmetric, so
    !f2 can be antisymmetrized too, which gives (h = E_m-E_n)
    !
    !   F = gam h L_n L_m - gam (L_n+L_m)/h + 2 (theta_m-theta_n)/h^2
    !
    !For h -> 0 the last two terms diverge and cancel each other, F ~ h. For close
    !levels their sum is therefore evaluated from its expansion around the middle
    !of the two levels, which is the error of the trapezoidal rule for
    !theta_m - theta_n = int g(E) dE,  g(E) = gam/((E-Ef)^2+gam^2):
    !
    !   F = gam h L_n L_m - h g''/6 - h^3 g''''/240
    !--------------------------------------------------------------------------
    real(dp), intent(in) :: E_n, E_m, L_n, L_m, theta_n, theta_m, Ef, gam
    real(dp) :: F

    real(dp) :: h, inv_h, x2, g2, L, d2g_6, d4g_240, expansion, exact
    logical :: close

    g2 = gam**2
    h  = E_m - E_n
    x2 = (0.5_dp*(E_n + E_m) - Ef)**2
    L  = 1/(x2 + g2)
    close = h**2 * L < 1.0e-4_dp        !where the errors of both expressions are smallest

    !second and fourth derivative of g, divided by 6 and 240, in the middle of the two levels
    d2g_6   = gam/3  * (3*x2 - g2) * L**3
    d4g_240 = gam/10 * (5*x2**2 - 10*x2*g2 + g2**2) * L**5
    expansion = - h*d2g_6 - h**3*d4g_240

    inv_h = 1/merge(1._dp, h, close)    !merge: no division by zero for equal energies
    exact = inv_h * (2*inv_h*(theta_m - theta_n) - gam*(L_n + L_m))

    F = gam*h*L_n*L_m + merge(expansion, exact, close)
end function

pure function is_split(p,n,m)
    !.false. for pairs that are degenerate up to rounding errors
    type(param_t), intent(in) :: p
    type(bands_t), intent(in) :: n, m
    logical :: is_split(size(n%E))
    is_split = abs(n%E - m%E) > p%zero_cutoff*epsilon(1._dp) * abs(n%E + m%E)
end function

subroutine set_bands(b,E,p)
    !the quantities in bands_t for energies E and parameters p
    type(bands_t), intent(inout) :: b
    real(dp), intent(in) :: E(:)
    type(param_t), intent(in) :: p
    b%E = E
    b%L = 1/((E-p%Ef)**2 + p%gam**2)
    b%theta = atan2(-p%gam,E-p%Ef)
end subroutine

end module

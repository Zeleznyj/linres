module formula_specs
!--------------------------------------------------------------------------
!Single source of truth for per-formula metadata (the integer `formula` axis).
!
!Adding a new formula = add ONE row to get_formula_spec (plus the formula itself:
!first order in linres_formulas, second order in boltzmann2_eval). Response order, required parameters (eps/T/omega), velocity-
!derivative need, and the gamma-scaling/distribution strategy all derive from it.
!
!Pure metadata: depends only on `constants`.
!--------------------------------------------------------------------------
use constants
implicit none
private

public :: formula_spec_t, get_formula_spec, get_formula_order
public :: GAMMA_INV, GAMMA_INV2, GAMMA_OMEGA, GAMMA_PER
public :: KERNEL_LINRES, KERNEL_BOLTZ2
public :: PAIRS_ALL, PAIRS_SYMMETRIC, PAIRS_OCC_EMPTY
public :: PARTS_BOTH, PARTS_RE, PARTS_IM

!gamma_kind: how the result scales with the broadening Gamma, which controls the
!reuse/distribution strategy in eval_k's evaluation loop.
integer, parameter :: GAMMA_INV   = 1  ! ~1/Gamma : compute once, scale by gam/gammas(i)   (1,3)
integer, parameter :: GAMMA_INV2  = 2  ! ~1/Gamma^2: compute once, scale by 1/gammas(i)^2   (21,22,23)
integer, parameter :: GAMMA_OMEGA = 3  ! frequency dependent, no gamma reuse                (101-104)
integer, parameter :: GAMMA_PER   = 4  ! computed per gamma, no reuse                        (2,11,12)

!which evaluation kernel in response_kernels
integer, parameter :: KERNEL_LINRES = 1   ! linres_formulas -> x(:,:)
integer, parameter :: KERNEL_BOLTZ2 = 2   ! boltzmann2_eval -> x(:,:,:)

!Optional declarations for the first order formulas (F_re, F_im in linres_formulas). They only
!make the evaluation faster, the defaults PAIRS_ALL and PARTS_BOTH are correct for every formula.
!tests/unit/test_fast checks the declarations of all the formulas.
!
!pairs of bands:
integer, parameter :: PAIRS_ALL       = 1  ! F(n,m) and F(m,n) are both evaluated
integer, parameter :: PAIRS_SYMMETRIC = 2  ! F_re(m,n) = F_re(n,m) and F_im(m,n) = -F_im(n,m)
integer, parameter :: PAIRS_OCC_EMPTY = 3  ! F(n,m) = 0 unless E_n <= Ef <= E_m
!parts of the matrix elements:
integer, parameter :: PARTS_BOTH = 1       ! F_re and F_im
integer, parameter :: PARTS_RE   = 2       ! F_im = 0
integer, parameter :: PARTS_IM   = 3       ! F_re = 0

type :: formula_spec_t
    integer :: id          = 0
    logical :: valid       = .false.
    integer :: order       = 1
    logical :: needs_eps   = .false.
    logical :: needs_T     = .false.
    logical :: needs_omega = .false.
    logical :: needs_curvature = .false.
    logical :: interband   = .false.      !controls the refinement in adaptive integration by default
    integer :: gamma_kind  = GAMMA_PER
    integer :: kernel      = KERNEL_LINRES
    integer :: pairs       = PAIRS_ALL
    integer :: parts       = PARTS_BOTH
end type

contains

pure function get_formula_spec(id) result(f)
    !--------------------------------------------------------------------------
    !The formula registry. One row per implemented formula. Keyword component
    !initialisation is used to avoid positional-constructor mistakes.
    !(Formula 24 is intentionally absent: boltzmann2_eval does not implement it
    ! and the original get_formula_order did not classify it.)
    !--------------------------------------------------------------------------
    integer, intent(in) :: id
    type(formula_spec_t) :: f

    select case (id)
    case (1)    ! Drude (zero-T), Poisson-kernel delta; needs epsilon
        f = formula_spec_t(id=1,  valid=.true., order=1, needs_eps=.true., &
                           gamma_kind=GAMMA_INV,  kernel=KERNEL_LINRES)
    case (2)    ! both-band Lorentzian product
        f = formula_spec_t(id=2,  valid=.true., order=1, pairs=PAIRS_SYMMETRIC, parts=PARTS_RE, &
                           gamma_kind=GAMMA_PER,  kernel=KERNEL_LINRES)
    case (3)    ! Fermi-Dirac derivative (thermal Drude); needs T
        f = formula_spec_t(id=3,  valid=.true., order=1, needs_T=.true., &
                           gamma_kind=GAMMA_INV,  kernel=KERNEL_LINRES)
    case (11)   ! interband (imaginary part)
        f = formula_spec_t(id=11, valid=.true., order=1, interband=.true., &
                           pairs=PAIRS_OCC_EMPTY, parts=PARTS_IM, &
                           gamma_kind=GAMMA_PER,  kernel=KERNEL_LINRES)
    case (12)   ! interband (real part, log term)
        f = formula_spec_t(id=12, valid=.true., order=1, interband=.true., &
                           pairs=PAIRS_SYMMETRIC, parts=PARTS_IM, &
                           gamma_kind=GAMMA_PER,  kernel=KERNEL_LINRES)
    case (101:104)  ! frequency-dependent optical conductivity; needs omega
        f = formula_spec_t(id=id, valid=.true., order=1, needs_omega=.true., interband=.true., &
                           pairs=PAIRS_OCC_EMPTY, &
                           gamma_kind=GAMMA_OMEGA, kernel=KERNEL_LINRES)
        if (id == 101) f%parts = PARTS_RE
        if (id == 102) f%parts = PARTS_IM
    case (21)   ! 2nd-order Boltzmann; needs T
        f = formula_spec_t(id=21, valid=.true., order=2, needs_T=.true., &
                           gamma_kind=GAMMA_INV2, kernel=KERNEL_BOLTZ2)
    case (22)   ! 2nd-order Boltzmann + band curvature; needs T, curvature
        f = formula_spec_t(id=22, valid=.true., order=2, needs_T=.true., needs_curvature=.true., &
                           gamma_kind=GAMMA_INV2, kernel=KERNEL_BOLTZ2)
    case (23)   ! 21 + 22; needs T, curvature
        f = formula_spec_t(id=23, valid=.true., order=2, needs_T=.true., needs_curvature=.true., &
                           gamma_kind=GAMMA_INV2, kernel=KERNEL_BOLTZ2)
    case default
        f%id = id
        f%valid = .false.
    end select
end function

pure function get_formula_order(id) result(order)
    !backwards-compatible helper (was a free function in input.f90)
    integer, intent(in) :: id
    integer :: order
    type(formula_spec_t) :: f
    f = get_formula_spec(id)
    order = f%order
end function

end module

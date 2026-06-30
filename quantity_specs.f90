module quantity_specs
!--------------------------------------------------------------------------
!Single source of truth for per-quantity metadata (the `calc`/`linres` axis).
!
!Adding a new response quantity = add ONE row to get_quantity_spec (plus, if it
!needs a new operator-construction pattern, one concrete type in quantity_ops).
!Everything else (n_op1, n_op12, tensor rank, n_X, projection rules, unit
!conversion, output label, output reshape) is derived from the row.
!
!Pure metadata: depends only on `constants`, so it can be used by input.f90 and
!response.f90 without pulling in generic_model (which would create a dependency
!cycle). Operator construction itself lives in quantity_ops (uses gen_model).
!--------------------------------------------------------------------------
use constants
implicit none
private

public :: quantity_spec_t, get_quantity_spec
public :: spec_n_op1, spec_n_op12, spec_tensor_rank, spec_n_X
public :: quantity_unit_factor, quantity_output_label, quantity_is_valid
public :: OP_NONE, OP_VELOCITY, OP_SPIN, OP_ORBITAL, OP_ANTICOMM_SV, OP_ANTICOMM_LV

!op_kind: how op1 (the first operator) is constructed. Drives the quantity_ops
!factory; defined here so input/response can reason about quantities without it.
integer, parameter :: OP_NONE        = 0   ! spectrum (no operator; early return)
integer, parameter :: OP_VELOCITY    = 1   ! cond : op1 = velocity matrix elements
integer, parameter :: OP_SPIN        = 2   ! cisp : per-projection spin vector
integer, parameter :: OP_ORBITAL     = 3   ! oree : orbital angular-momentum vector
integer, parameter :: OP_ANTICOMM_SV = 4   ! she  : 1/2 {s,v}
integer, parameter :: OP_ANTICOMM_LV = 5   ! ohe  : 1/2 {l,v}

type :: quantity_spec_t
    character(len=16) :: name      = ''
    logical           :: valid     = .false.
    integer           :: op_kind   = OP_NONE
    integer           :: base_rank = 0        ! tensor rank without response order
                                              !   cond/cisp/oree = 1, she/ohe = 2, spectrum = 0
    logical           :: allows_projections = .false.  ! only cisp
    logical           :: is_spectrum = .false.
end type

contains

pure function get_quantity_spec(name) result(s)
    !--------------------------------------------------------------------------
    !The quantity registry. One row per supported quantity.
    !--------------------------------------------------------------------------
    character(len=*), intent(in) :: name
    type(quantity_spec_t) :: s

    select case (trim(name))
    !                          name        valid  op_kind         base_rank proj    spectrum
    case ('cond')
        s = quantity_spec_t('cond',     .true., OP_VELOCITY,    1, .false., .false.)
    case ('cisp')
        s = quantity_spec_t('cisp',     .true., OP_SPIN,        1, .true.,  .false.)
    case ('oree')
        s = quantity_spec_t('oree',     .true., OP_ORBITAL,     1, .false., .false.)
    case ('she')
        s = quantity_spec_t('she',      .true., OP_ANTICOMM_SV, 2, .false., .false.)
    case ('ohe')
        s = quantity_spec_t('ohe',      .true., OP_ANTICOMM_LV, 2, .false., .false.)
    case ('spectrum')
        s = quantity_spec_t('spectrum', .true., OP_NONE,        0, .false., .true.)
    case default
        s%name = name
        s%valid = .false.
    end select
end function

pure function quantity_is_valid(name) result(ok)
    character(len=*), intent(in) :: name
    logical :: ok
    type(quantity_spec_t) :: s
    s = get_quantity_spec(name)
    ok = s%valid
end function

pure function spec_n_op12(s) result(n)
    !per-projection operator block size: 3 for vector quantities, 9 for {.,v}
    type(quantity_spec_t), intent(in) :: s
    integer :: n
    n = 3 ** s%base_rank      ! base_rank 0->1, 1->3, 2->9
end function

pure function spec_n_op1(s, n_projs) result(n)
    !number of first operators stored in op1_ele
    type(quantity_spec_t), intent(in) :: s
    integer, intent(in) :: n_projs
    integer :: n
    if (s%is_spectrum) then
        n = 1
    else if (s%allows_projections) then
        n = spec_n_op12(s) * n_projs
    else
        n = spec_n_op12(s)
    end if
end function

pure function spec_tensor_rank(s, order) result(r)
    type(quantity_spec_t), intent(in) :: s
    integer, intent(in) :: order
    integer :: r
    r = s%base_rank + order
end function

pure function spec_n_X(s, order) result(nX)
    !flattened output tensor length = 3**(base_rank + order); spectrum = 1
    type(quantity_spec_t), intent(in) :: s
    integer, intent(in) :: order
    integer :: nX
    if (s%is_spectrum) then
        nX = 1
    else
        nX = 3 ** spec_tensor_rank(s, order)
    end if
end function

pure function quantity_unit_factor(name, order, vol) result(f)
    !--------------------------------------------------------------------------
    !Full unit-conversion factor for a quantity (ported verbatim from the
    !former response.f90 get_unit_conversion_factor string ladder). vol is the
    !unit-cell volume in Ang^3.
    !--------------------------------------------------------------------------
    character(len=*), intent(in) :: name
    integer, intent(in) :: order
    real(dp), intent(in) :: vol
    real(dp) :: f

    f = 1.0_dp
    !prefactor for the k-sum -> integral
    f = f / (2*pi)**3
    !per-unit-cell-volume (Ang^3 -> m^3)
    !NOTE: kept as a single-precision literal to match the original code exactly
    !(behaviour-preserving; using 1e-30_dp would shift results at the ~1e-9 level).
    f = f / 1e-30

    if (order == 1) then
        f = f * 1e-10_dp / eV
    elseif (order == 2) then
        f = f * 1e-20_dp / eV**2
    endif

    select case (trim(name))
    case ('cisp')
        !spin per unit cell per E-field; /2 because smat is the Pauli matrix
        f = f * vol * 1e-30_dp / 2
    case ('oree')
        f = f * vol * 1e-30_dp
    case ('cond')
        f = f * (-eele) * 1e-10_dp
        if (order == 1) f = f / 1e2_dp
    case ('she')
        f = f * 1e-10_dp / 2
        if (order == 1) then
            f = f * eele / 1e2_dp
        else if (order == 2) then
            f = f * eele
        endif
    case ('ohe')
        f = f * 1e-10_dp
        if (order == 1) then
            f = f * eele / 1e2_dp
        else if (order == 2) then
            f = f * eele
        endif
    case ('spectrum')
        ! arbitrary units; overrides the common prefactor above
        f = 1.0_dp / (2*pi)**3
    end select
end function

pure function quantity_output_label(name, order) result(label)
    !--------------------------------------------------------------------------
    !Human-readable units label printed by response.f90. Returns '' when the
    !original code printed no label for this (quantity, order) combination.
    !--------------------------------------------------------------------------
    character(len=*), intent(in) :: name
    integer, intent(in) :: order
    character(len=80) :: label

    label = ''
    if (order == 1) then
        select case (trim(name))
        case ('cisp');  label = 'CISP in units of hbar*m/V'
        case ('oree');  label = 'Orbital Rashba-Edelsterin effect in units of hbar*m/V'
        case ('cond');  label = 'Conductivity in units of 1/(Ohm*cm)'
        case ('she');   label = 'SHE in units of hbar/e/Omega/cm'
        case ('ohe');   label = 'OHE in units of hbar/e/Omega/cm'
        end select
    else if (order == 2) then
        select case (trim(name))
        case ('cond');  label = 'Second-order conductivity in units of 1/(Omega*V)'
        case ('she');   label = 'Second-order spin conductivity in units of hbar/e/(Omega*V)'
        end select
    end if
end function

end module

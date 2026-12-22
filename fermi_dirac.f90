module fermi_dirac
!--------------------------------------------------------------------------
!Derivatives of the Fermi-Dirac distribution function. Depends only on
!`constants`, so that the module formulas_mod can be used when reading the input.
!--------------------------------------------------------------------------
use constants
implicit none
private
public :: Fermi_Dirac_d1, Fermi_Dirac_d2

contains

function Fermi_Dirac_d1(E,Ef,T,tres) result(f)
    !--------------------------------------------------------------------------
    !First derivative of the Fermi-Dirac distribution function
    !--------------------------------------------------------------------------
    real(dp), intent(in) :: E
    real(dp), intent(in) :: Ef
    real(dp), intent(in) :: T
    integer, intent(in), optional :: tres
    real(dp) :: f

    integer :: tres_in
    real(dp) :: kT

    if (.not. present(tres)) then
        tres_in = 50
    else
        tres_in = tres
    endif
    kT = kB * T
    if ( abs( (E - Ef) / kT ) > tres_in ) then
        f = 0._dp
    else
        f = -1 / kT / (1 + exp( (E - Ef) / kT ))**(2) * exp( (E - Ef) / kT )
    endif

end function

function Fermi_Dirac_d2(E,Ef,T,tres) result(f)
    !--------------------------------------------------------------------------
    !Second derivative of the Fermi-Dirac distribution function
    !--------------------------------------------------------------------------
    real(dp), intent(in) :: E
    real(dp), intent(in) :: Ef
    real(dp), intent(in) :: T
    integer, intent(in), optional :: tres
    real(dp) :: f

    integer :: tres_in
    real(dp) :: kT

    if (.not. present(tres)) then
        tres_in = 50
    else
        tres_in = tres
    endif
    kT = kB * T
    if ( abs( (E - Ef) / kT ) > tres_in ) then
        f = 0._dp
    else
        f = 1 / kT**2 *  2 * ( 1 + exp( (E - Ef) / kT ) )**(-3) * exp(  2*(E - Ef) / kT) - &
            1 / kT**2 * ( 1 + exp( (E - Ef) / kT ) )**(-2) * exp(  (E - Ef) / kT) 
    endif

end function

end module

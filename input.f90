module input
use constants
use iso_fortran_env, only: input_unit
implicit none
!--------------------------------------------------------------------------
!Contains all the necessary input parameters and subroutine for reading them.
!--------------------------------------------------------------------------

integer :: nk(3)
real(dp) :: gam
real(dp) :: Ef

contains

subroutine read_input(nk,gam,Ef)
    integer, intent(out) :: nk(3)
    real(dp), intent(out) :: gam
    real(dp), intent(out) :: Ef

    !read(input_unit,*) nk
    !read(input_unit,*) gam
    !read(input_unit,*) Ef

    integer :: u

    open(newunit=u, file=input_file, status='old')

    read(u,*) nk
    read(u,*) gam
    read(u,*) Ef

end subroutine

end module


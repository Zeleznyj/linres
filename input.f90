module input
use constants
use iso_fortran_env, only: input_unit
implicit none
!--------------------------------------------------------------------------
!Contains all the necessary input parameters and subroutine for reading them.
!--------------------------------------------------------------------------

type input_type
    character(len=100) :: linres
    integer :: nk(3)
    real(dp), allocatable :: gam(:)
    real(dp) :: Ef
    integer :: n_even
    integer, allocatable :: for_even(:)
    integer :: n_odd
    integer, allocatable :: for_odd(:)
    real(dp) :: eps
    integer :: n_projs
    integer, allocatable :: atoms(:)
end type

type projs_type
    integer :: n_atoms
    integer, allocatable :: n_orbs(:)
    integer, allocatable :: orbs(:,:)
end type

contains

subroutine read_input(inp)
    type(input_type), intent(out) :: inp

    integer :: ngam
    real(dp) :: gam1, gamf
    integer :: i
    integer :: u

    open(newunit=u, file=input_file, status='old')

    read(u,*) inp%linres
    read(u,*) inp%nk
    read(u,*) ngam,gam1,gamf
    read(u,*) inp%Ef
    read(u,*) inp%n_even
    allocate(inp%for_even(inp%n_even))
    if (inp%n_even /= 0) read(u,*) inp%for_even
    read(u,*) inp%n_odd
    allocate(inp%for_odd(inp%n_odd))
    if (inp%n_odd /= 0) read(u,*) inp%for_odd
    read(u,*) inp%eps
    read(u,*) inp%n_projs
    allocate(inp%atoms(inp%n_projs))
    if (inp%n_projs > 0 ) read(u,*) inp%atoms

    allocate(inp%gam(ngam))
    if (ngam == 1) then
        inp%gam(1) = gam1
    else
        do i=1,ngam
            inp%gam(i) = 10._dp ** ( (log10(gamf)-log10(gam1)) * (i-1)/(ngam-1) + log10(gam1))
        end do
    endif

end subroutine

subroutine read_projs(projs)
    type(projs_type), intent(out) :: projs

    integer :: i
    integer :: max_norb
    integer :: u

    open(newunit=u, file=projs_file, status='old')

    read(u,*) projs%n_atoms 
    allocate(projs%n_orbs(projs%n_atoms))
    do i=1,projs%n_atoms
        read(u,*) projs%n_orbs(i)
        read(u,*) 
    end do
    max_norb = maxval(projs%n_orbs)
    allocate(projs%orbs(max_norb,projs%n_atoms))
    rewind(u)
    read(u,*)
    do i=1,projs%n_atoms
        read(u,*) 
        read(u,*) projs%orbs(:,i)
    end do

end subroutine

end module




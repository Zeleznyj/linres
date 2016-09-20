program sot_wannier
use constants
use input
use read, only: read_Hr, read_structure
use eval_k, only: create_Hk2, eigen, create_vk2, mat_ele
use k_integrate, only: find_recvecs
implicit none

type(input_type) :: inp
integer :: i
integer :: n_wann

call read_input(inp)


write(*,*) inp%linres

if ( inp%linres == 'she' ) then
    write(*,*) 'jo'
end if


end program



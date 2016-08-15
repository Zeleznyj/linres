program sot_wannier
use constants
use input
use read, only: read_Hr, read_structure
use eval_k, only: create_Hk2, eigen, create_vk2, mat_ele
use k_integrate, only: find_recvecs
implicit none

type(tinput) :: inp
type(projs_type) :: projs
integer :: i
integer :: n_wann
complex(dp) :: smat(:,:,:)

call read_input(inp)

call read_projs(projs)

n_wann = 124

end program



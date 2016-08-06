!This calculates the current-induced spin-polarization
program cisp
use mpi
use constants
use input
use read, only: read_Hr_para,read_structure
use eval_k, only: cisp_inter_k
use k_integrate, only: cross_product,integrate_sum_1uc_para
implicit none

integer :: i,j
real(dp) :: X(3,3)
real(dp) :: Xtot(3,3)
real(dp) :: t1,t2,t3,t4
integer :: ierr,rank,ntasks
integer :: nktot
integer :: n_wann
integer :: n_r
integer, allocatable :: r_deg(:)
integer, allocatable :: rpts(:,:)
complex(dp), allocatable :: Hr(:,:,:)
real(dp) :: latt_vecs(3,3)
real(dp) :: vol
integer :: u

character(len=100), parameter :: output_file = 'cisp_out'

call mpi_init(ierr)
call mpi_comm_rank(mpi_comm_world,rank,ierr)
if (rank == 0) then 
    call cpu_time(t1)
endif
call mpi_comm_size(mpi_comm_world,ntasks,ierr)

call read_Hr_para(n_wann,n_r,r_deg,rpts,Hr)
if (rank == 0) then 
    call cpu_time(t2)
endif

call read_structure(latt_vecs)

call read_input(nk,gam,Ef)

nktot = nk(1)*nk(2)*nk(3)
if (rank == 0) then
    if ((nktot/ntasks)*ntasks /= nktot) then
        write(*,*) 'Use commensurate number of kpoints and tasks for best result'
    endif
endif


if (rank == 0) then 
    call cpu_time(t3)
endif

X = reshape(integrate_sum_1uc_para(func,9,nk,latt_vecs,rank),[3,3])
vol = dot_product(latt_vecs(:,1),cross_product(latt_vecs(:,2),latt_vecs(:,3)))
write(*,*) vol
!Convert to units of hbar * V / m - it's a spin per unit cell per unit electric field
X = X * vol / (2*pi)**3 * 1e-10_dp / 2  / eV
call mpi_reduce(X,Xtot,9,mpi_double_precision,mpi_sum,0,mpi_comm_world,ierr)

if (rank == 0) then 
    call cpu_time(t4)
endif

if (rank == 0) then
    open(newunit=u, file=output_file)
    write(u,*) 'reading input took', t2-t1, 's'
    write(u,*) 'calculaton took', t4-t3, 's'
    do i =1,3
        write(u,*) (Xtot(i,j),j=1,3)
    end do
endif

call mpi_finalize(ierr)

contains 

    function func(k,n)
        real(dp), intent(in) :: k(3)
        integer, intent(in) :: n
        real(dp) :: func(n)

        real(dp) :: Xo(3,3)

        call cisp_inter_k(k,r_deg,rpts,Hr,gam,Ef,Xo)
        func = reshape(Xo,[9])

    end function


end program

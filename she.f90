!This calculates the spin-Hall effect
program she
use mpi
use constants
use input
use read, only: read_hr,read_Hr_para,read_structure
use eval_k, only: she_inter_k
use k_integrate, only: integrate_sum_1uc_para
implicit none

integer :: i,j,l
real(dp) :: X(3,3,3)
real(dp) :: Xtot(3,3,3)
real(dp) :: t1,t2,t3,t4
integer :: ierr,rank,ntasks
integer :: nktot
integer :: n_wann
integer :: n_r
integer, allocatable :: r_deg(:)
integer, allocatable :: rpts(:,:)
complex(dp), allocatable :: Hr(:,:,:)
real(dp) :: latt_vecs(3,3)
integer :: u

character(len=100), parameter :: output_file = 'she_out'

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

!output is in hbar*Omega/(A*e), hbar is the unit of spin
X = reshape(integrate_sum_1uc_para(func,27,nk,latt_vecs,rank),[3,3,3])
!to get proper units we have to divide by 2 to get correct spin and convert A to cm
!We also have to divide by 2pi^3 because thats missing in the k integral
!then we have result in hbar/e/Omega/cm
X = X * 10**8 /2 / (2*pi)**3
call mpi_reduce(X,Xtot,27,mpi_double_precision,mpi_sum,0,mpi_comm_world,ierr)

if (rank == 0) then 
    call cpu_time(t4)
endif

if (rank == 0) then
    open(newunit=u, file=output_file)
    write(u,*) 'reading input took', t2-t1, 's'
    write(u,*) 'calculaton took', t4-t3, 's'
    do i =1,3
        write(u,*) 'spin_component', i
        do l=1,3
            write(u,*) (Xtot(i,l,j),j=1,3)
        end do
        write(u,*)
    end do
endif

call mpi_finalize(ierr)

contains 

    function func(k,n)
        real(dp), intent(in) :: k(3)
        integer, intent(in) :: n
        real(dp) :: func(n)

        real(dp) :: Xo(3,3,3)

        call she_inter_k(k,r_deg,rpts,Hr,gam,Ef,Xo)
        func = reshape(Xo,[27])

    end function


end program

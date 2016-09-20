!This calculates the spin-Hall effect
program she
use mpi
use constants
use input
use read, only: read_hr,read_Hr_para,read_structure
use eval_k, only: she_inter_k
use k_integrate, only: integrate_sum_1uc_para
implicit none

integer :: i,j,l,m,n
real(dp), allocatable :: X(:,:,:,:,:)
real(dp), allocatable :: Xtot(:,:,:,:,:)
real(dp) :: t1,t2,t3,t4
integer :: ierr,rank,ntasks
integer :: nktot, nfors
integer :: n_wann, n_gam
integer :: n_r
integer, allocatable :: r_deg(:)
integer, allocatable :: rpts(:,:)
complex(dp), allocatable :: Hr(:,:,:)
real(dp) :: latt_vecs(3,3)
integer :: u
type(input_type) :: inp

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

call read_input(inp)

nktot = inp%nk(1)*inp%nk(2)*inp%nk(3)
if (rank == 0) then
    if ((nktot/ntasks)*ntasks /= nktot) then
        write(*,*) 'Use commensurate number of kpoints and tasks for best result'
    endif
endif

n_gam = size(inp%gam)
nfors = inp%n_even + inp%n_odd
allocate(X(3,3,3,n_gam,nfors))
allocate(Xtot(3,3,3,n_gam,nfors))

if (rank == 0) then 
    call cpu_time(t3)
endif

!output is in hbar*Omega/(A*e), hbar is the unit of spin
X = reshape(integrate_sum_1uc_para(func,27*n_gam*nfors,inp%nk,latt_vecs,rank),[3,3,3,n_gam,nfors])
!to get proper units we have to divide by 2 to get correct spin and convert A to cm
!We also have to divide by 2pi^3 because thats missing in the k integral
!then we have result in hbar/e/Omega/cm
X = X * 10**8 /2 / (2*pi)**3
call mpi_reduce(X,Xtot,27*n_gam*nfors,mpi_double_precision,mpi_sum,0,mpi_comm_world,ierr)

if (rank == 0) then 
    call cpu_time(t4)
endif

if (rank == 0) then
    open(newunit=u, file=output_file, recl=300)
    write(u,*) 'reading input took', t2-t1, 's'
    write(u,*) 'calculaton took', t4-t3, 's'
    do m=1,n_gam
            
        write(u,*) '*****************************'
        write(u,*) 'Gamma: ', inp%gam(m)

        do n =1,inp%n_even
            write(u,*) 'Even part, formula: ', inp%for_even(n)
            do i =1,3
                write(u,*) 'spin_component', i
                do l=1,3
                    write(u,*) (Xtot(i,l,j,m,n),j=1,3)
                end do
                write(u,*)
            end do
        end do

        do n =1,inp%n_odd
            write(u,*) 'Odd part, formula: ', inp%for_odd(n)
            do i =1,3
                write(u,*) 'spin_component', i
                do l=1,3
                    write(u,*) (Xtot(i,l,j,m,n+inp%n_even),j=1,3)
                end do
                write(u,*)
            end do
        end do

    end do
endif

if (rank == 0 ) then
    write(u,*) 
    write(u,*) '*****************************'
    write(u,*) 'Unformatted output:'
    do i=1,3
        do l=1,3
            do j=1,3
                do m=1,n_gam
                    do n=1,nfors
                        write(u,*) i,j,l,inp%gam(m),n,Xtot(i,j,l,m,n)
                    end do
                end do
            end do
        end do
    end do
end if

call mpi_finalize(ierr)

contains 

    function func(k,n)
        real(dp), intent(in) :: k(3)
        integer, intent(in) :: n
        real(dp) :: func(n)

        real(dp), allocatable :: Xo(:,:,:,:,:)

        call she_inter_k(k,r_deg,rpts,Hr,inp,Xo)
        func = reshape(Xo,[27*n_gam*nfors])

    end function


end program

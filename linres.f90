!This calculates the current-induced spin-polarization
program linres
use mpi
use constants
use input
use read, only: read_Hr_para,read_structure
use eval_k, only: linres_k
use k_integrate, only: cross_product,integrate_sum_1uc_para
implicit none

integer :: i,j,l,m,n
real(dp), allocatable :: X(:,:,:,:,:)
real(dp), allocatable :: Xtot(:,:,:,:,:)
real(dp) :: t1,t2,t3,t4
real(dp) :: times(10,2)
integer :: ierr,rank,ntasks
integer :: nktot, n_fors
integer :: n_wann, n_gam, n_projs
integer :: n_r
integer, allocatable :: r_deg(:)
integer, allocatable :: rpts(:,:)
complex(dp), allocatable :: Hr(:,:,:)
real(dp) :: latt_vecs(3,3)
real(dp) :: vol
integer :: u
type(input_type) :: inp
type(projs_type) :: projs
integer, allocatable :: atoms(:)

character(len=100), parameter :: output_file = 'linres_out'
times = 0_dp

call mpi_init(ierr)
call mpi_comm_rank(mpi_comm_world,rank,ierr)
if (rank == 0) then 
    t1 = mpi_wtime()
endif
call mpi_comm_size(mpi_comm_world,ntasks,ierr)

call read_Hr_para(n_wann,n_r,r_deg,rpts,Hr)
if (rank == 0) then 
    t2 = mpi_wtime()
endif

call read_structure(latt_vecs)

call read_input(inp)

if (inp%n_projs > 0) then
    call read_projs(projs)
endif

nktot = inp%nk(1)*inp%nk(2)*inp%nk(3)
if (rank == 0) then
    if ((nktot/ntasks)*ntasks /= nktot) then
        write(*,*) 'Use commensurate number of kpoints and tasks for best result'
    endif
endif

n_gam = size(inp%gam)
n_fors = inp%n_even + inp%n_odd
n_projs = max(1,inp%n_projs)
allocate(X(3,3,n_gam,n_fors,n_projs))
allocate(Xtot(3,3,n_gam,n_fors,n_projs))

allocate(atoms(n_projs))
if (inp%n_projs == 0) then
    atoms(1) = 0
else
    atoms = inp%atoms
endif


if (rank == 0) then 
    t3 = mpi_wtime()
endif

X = reshape(integrate_sum_1uc_para(func,9*n_gam*n_fors*n_projs,inp%nk,latt_vecs,rank),[3,3,n_gam,n_fors,n_projs])
vol = dot_product(latt_vecs(:,1),cross_product(latt_vecs(:,2),latt_vecs(:,3)))
if (inp%linres == 'cisp') then
    !Convert to units of hbar * V / m - it's a spin per unit cell per unit electric field
    X = X * vol / (2*pi)**3 * 1e-10_dp / 2  / eV
elseif (inp%linres == 'cond') then
    X = X  * (-eele) / (2*pi)**3 * 1e-8_dp / eV / 1e-16_dp
endif

call mpi_reduce(X,Xtot,9*n_gam*n_fors*n_projs,mpi_double_precision,mpi_sum,0,mpi_comm_world,ierr)

if (rank == 0) then 
    t4 = mpi_wtime()
endif

if (rank == 0) then
    open(newunit=u, file=output_file, recl=300)
    write(u,*) 'total number of k-points', inp%nk(1)*inp%nk(2)*inp%nk(3)
    write(u,*) 'number of processes', ntasks
    write(u,*) 'reading input took', t2-t1, 's'
    write(u,*) 'calculation took', t4-t3, 's'
    write(u,*) 'time per 1 process and 1000 k points', (t4-t3) * ntasks / (inp%nk(1)*inp%nk(2)*inp%nk(3))
    write(u,*) 
    write(u,*) 'Detailed timings:'
    write(u,*) 'constructing the velocity operator took:', times(1,2)-times(1,1), 's'
    write(u,*) 'constructing Hk took:', times(7,2)-times(7,1), 's'
    write(u,*) 'diagonalizing the Hamiltonian took:', times(8,2)-times(8,1), 's'
    write(u,*) 'constructing the spin-operator (for all projections) took:', times(2,2)-times(2,1), 's'
    write(u,*) 'matrix elements of velocity took:', times(3,2)-times(3,1), 's'
    write(u,*) 'matrix elements of spin(for all projections) took:', times(4,2)-times(4,1), 's'
    write(u,*) 'evaluating all the linear response formulas for all gammas took:', times(5,2)-times(5,1), 's'
    write(u,*) 'linres_k total:', times(6,2)-times(6,1), 's'
    write(u,*) 
    if (inp%linres == 'cisp') then
        write(u,*) 'Units are hbar*V/m'
    elseif (inp%linres == 'cond') then
        write(u,*) 'Units are 1/(Ohm*cm)'
    endif

    do l=1,n_gam
        write(u,*) '*****************************'
        write(u,*) 'Gamma: ', inp%gam(l)
        do n=1,n_projs
            if (inp%n_projs > 0 ) then
                if (inp%atoms(n)==0) then
                    write(u,*) 'Total:'
                else
                    write(u,*) 'Projection on atom', inp%atoms(n)
                endif
            endif
            do m=1,inp%n_even
                write(u,*) 'Even part, formula: ', inp%for_even(m)
                do i =1,3
                    write(u,*) (Xtot(i,j,l,m,n),j=1,3)
                end do
                write(u,*)
            end do
            do m=1,inp%n_odd
                write(u,*) 'Odd part, formula: ', inp%for_odd(m)
                do i =1,3
                    write(u,*) (Xtot(i,j,l,m+inp%n_even,n),j=1,3)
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
        do j=1,3
            do l=1,n_gam
                do m=1,n_fors
                    do n=1,n_projs
                        write(u,*) i,j,inp%gam(l),m,atoms(n),Xtot(i,j,l,m,n)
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

        if (inp%n_projs > 0) then 
            call linres_k(k,r_deg,rpts,Hr,inp,Xo,projs,times)
        else
            call linres_k(k,r_deg,rpts,Hr,inp,Xo,times=times)
        endif
        func = reshape(Xo,[9*n_gam*n_fors*n_projs])

    end function


end program

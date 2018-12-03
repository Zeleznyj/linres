program linres
!--------------------------------------------------------------------------
!This calculates various linear response quantities using either a wannier
!tb Hamiltonian or an empirical tight-binding Hamiltonian
!--------------------------------------------------------------------------

use mpi
use constants
use input
use eval_k, only: linres_k
use k_integrate, only: cross_product,integrate_sum_1uc_para,integrate_sum_1uc_boundaries
use generic_model
use wann_model_mod
use tb_model_mod
use Rashba_model_mod
implicit none

integer :: i,j,l,m,n,o,q
real(dp), allocatable :: X(:,:,:,:,:)
real(dp), allocatable :: Xtot(:,:,:,:,:)
real(dp) :: t1,t2,t3,t4
real(dp) :: times(10,2)
integer :: ierr,rank,ntasks
integer :: nktot, n_fors
integer :: n_gam, n_projs, nEf
real(dp) :: latt_vecs(3,3)
real(dp) :: vol
type(input_type) :: inp
type(projs_type) :: projs
integer, allocatable :: atoms(:)
class(gen_model), allocatable :: model
real(dp) :: Xcond2(3,3,3)

character(len=10), parameter :: version = '0.4.11'
times = 0_dp

call mpi_init(ierr)
call mpi_comm_rank(mpi_comm_world,rank,ierr)
if (rank == 0) then 
    t1 = mpi_wtime()
endif
call mpi_comm_size(mpi_comm_world,ntasks,ierr)

call read_structure(latt_vecs)

call read_input(inp)

if (rank == 0) then 
    write(*,*) 'Parsed input'
    write(*,*) '*****************************'
    call write_input()
    write(*,*) '*****************************'
    write(*,*) ''
endif

call test_input(inp)

!we initialize the model chosen in the input
if (inp%model == 'wann') then
    allocate(wann_model::model)
else if (inp%model == 'tb') then
    allocate(tb_model::model)
else if (inp%model == 'Rashba') then
    allocate(Rashba_model::model)
else
    stop 'wrong model type in input'
endif
call model%init()

call model%get_latt_vecs(latt_vecs)

if (rank == 0) then 
    t2 = mpi_wtime()
endif

!if there are projections read them
if (inp%n_projs > 0) then
    call read_projs(projs)
    if (inp%model == 'wann') then
        call model%def_projs(projs)
    else if (inp%model == 'tb') then
        call model%def_projs(projs)
    endif
endif

nktot = inp%nk(1)*inp%nk(2)*inp%nk(3)
!parallelization is the most efficient for commensurate number of kpoints and tasks, but 
!this doesnt matter in most cases
if (rank == 0) then
    if ((nktot/ntasks)*ntasks /= nktot) then
        write(*,*) 'Use commensurate number of kpoints and tasks for best result'
    endif
endif

n_gam = size(inp%gam)
nEf = size(inp%Ef)
n_fors = inp%n_fors
n_projs = max(1,inp%n_projs)
allocate(X(inp%n_op1,3,n_gam,nEf,n_fors))
allocate(Xtot(inp%n_op1,3,n_gam,nEf,n_fors))

allocate(atoms(n_projs))
if (inp%n_projs == 0) then
    atoms(1) = 0
else
    atoms = inp%atoms
endif

if (rank == 0) then 
    t3 = mpi_wtime()
endif

if (inp%formulas(1) /= 24) then
    !integrate the linear response formular over k
    X = reshape(integrate_sum_1uc_para(func,inp%n_op1*3*n_gam*nEf*n_fors,inp%nk,latt_vecs,rank),&
        [inp%n_op1,3,n_gam,nEf,n_fors])
    vol = dot_product(latt_vecs(:,1),cross_product(latt_vecs(:,2),latt_vecs(:,3)))
    !convert to correct units
    if (inp%linres == 'cisp') then
        !Convert to units of hbar * V / m - it's a spin per unit cell per unit electric field
        X = X * vol / (2*pi)**3 * 1e-10_dp / 2  / eV
    elseif (inp%linres == 'cond') then
        !convert to units 1/Omega/cm
        X = X  * (-eele) / (2*pi)**3 * 1e-8_dp / eV / 1e-16_dp
    elseif (inp%linres == 'she' .or. inp%linres == 'she2') then
        !to get proper units we have to divide by 2 to get correct spin and convert A to cm
        !We also have to divide by 2pi^3 because thats missing in the k integral
        !then we have result in hbar/e/Omega/cm
        X = X * 10**8 /2 / (2*pi)**3
    elseif (inp%linres == 'cond2') then
        !just need to include the 2pi^3 factor which is missing in the integral
        X = X / (2*pi)**3 
    endif
else
    X = reshape(integrate_sum_1uc_boundaries(func_24,inp%n_op1*3*n_gam*nEf*n_fors,inp%nk,latt_vecs),&
        [inp%n_op1,3,n_gam,nEf,n_fors])
endif

call mpi_reduce(X,Xtot,inp%n_op1*3*n_gam*nEf*n_fors,mpi_double_precision,mpi_sum,0,mpi_comm_world,ierr)

if (rank == 0) then 
    t4 = mpi_wtime()
endif

!prints the output
if (rank == 0) then
    write(*,*) 'Version: ', version
    write(*,*) 'total number of k-points', inp%nk(1)*inp%nk(2)*inp%nk(3)
    write(*,*) 'number of processes', ntasks
    write(*,*) 'reading input took', t2-t1, 's'
    write(*,*) 'calculation took', t4-t3, 's'
    write(*,*) 'time per 1 process and 1000 k points', (t4-t3) * ntasks / (inp%nk(1)*inp%nk(2)*inp%nk(3))
    write(*,*) 
    write(*,*) 'Detailed timings:'
    write(*,*) 'constructing the velocity operator took:', times(1,2)-times(1,1), 's'
    write(*,*) 'constructing Hk took:', times(7,2)-times(7,1), 's'
    write(*,*) 'diagonalizing the Hamiltonian took:', times(8,2)-times(8,1), 's'
    write(*,*) 'constructing the spin-operator (for all projections) took:', times(3,2)-times(3,1), 's'
    write(*,*) 'matrix elements of velocity took:', times(2,2)-times(2,1), 's'
    write(*,*) 'matrix elements of spin(for all projections) took:', times(4,2)-times(4,1), 's'
    write(*,*) 'evaluating all the linear response formulas for all gammas took:', times(5,2)-times(5,1), 's'
    write(*,*) 'linres_k total:', times(6,2)-times(6,1), 's'
    write(*,*) 
    if (inp%linres == 'cisp') then
        write(*,*) 'CISP in units of hbar*V/m'
    elseif (inp%linres == 'cond') then
        write(*,*) 'Conductivity in units of 1/(Ohm*cm)'
    elseif (inp%linres == 'she' .or. inp%linres == 'she2') then
        write(*,*) 'SHE in units of hbar/e/Omega/cm'
    elseif (inp%linres == 'cond2') then
        write(*,*) 'Cond2 in units of 1/(Omega*V)'
    endif

    
    do l=1,n_gam
        write(*,*) '*****************************'
        write(*,*) 'Gamma: ', inp%gam(l)
        do q=1,nEf
            if ( nEf > 1) then
                write(*,*)
                write(*,*) 'fermi level:', inp%Ef(q)
            endif
            do n=1,n_projs
                if (inp%n_projs > 0 ) then
                    if (inp%atoms(n)==0) then
                        write(*,*) 'Total:'
                    else
                        write(*,*) 'Projection on atom', inp%atoms(n)
                    endif
                endif
                do m=1,inp%n_fors
                    write(*,*) 'Formula: ', inp%formulas(m)
                    if (inp%linres == 'cond' .or. inp%linres == 'cisp') then
                        do i =1,3
                            write(*,*) (Xtot((n-1)*3+i,j,l,q,m),j=1,3)
                        end do
                    else if (inp%linres == 'she') then
                        do i=1,3
                            write(*,*) 'spin_component', i
                            do j=1,3
                                write(*,*) (Xtot((i-1)*3+j,o,l,q,m),o=1,3)
                            end do
                            write(*,*)
                        end do
                    else if (inp%linres == 'cond2') then
                        xcond2 = reshape(Xtot(:,:,l,q,m),[3,3,3])
                        do i=1,3
                            do j=1,3
                                do o=1,3
                                    write(*,*) i,j,o, Xcond2(i,j,o)
                                enddo
                            enddo
                        end do
                    end if
                    write(*,*)
                end do
            end do
        end do
    end do
endif

if ( rank == 0 ) then
    write(*,*) 
    write(*,*) '*****************************'
    write(*,*) 'Input parameters'
    write(*,*) 'Calculation:', inp%linres
    write(*,*) 'Model:', inp%model
    write(*,*) 'nk:', inp%nk(:)
    write(*,*) 'gamma:', inp%gam(:)
    write(*,*) 'Ef:', inp%Ef(:)
    write(*,*) 'Formulas:', inp%formulas(:)
    write(*,*) 'Epsilon:', inp%eps
    if (inp%n_projs > 0) then
        write(*,*) 'Projections:', inp%atoms(:)
    end if
    if (inp%model == 'wann') then
        write(*,*) 'f_type:', model%f_type
    end if
endif

!This just dumps the Xtot array without any formatting (though it is a formatted file in the fortran
!terminology)
if (rank == 0 ) then
    write(*,*) 
    write(*,*) '*****************************'
    write(*,*) 'Unformatted output:'
    do i=1,inp%n_op1
        do j=1,3
            do l=1,n_gam
                do q=1,nEf
                    do m=1,n_fors
                        write(*,*) i,j,inp%gam(l),inp%Ef(q),m,Xtot(i,j,l,q,m)
                    end do
                end do
            end do
        end do
    end do
end if

call mpi_finalize(ierr)

contains 

    !this is a wrapper for the linres_k function so that this function can be sent to k_integrate
    function func(k,n)
        real(dp), intent(in) :: k(3)
        integer, intent(in) :: n
        real(dp) :: func(n)

        real(dp), allocatable :: Xo(:,:,:,:,:)

        call linres_k(k,model,inp,Xo,times=times)
        func = reshape(Xo,[inp%n_op1*3*n_gam*nEf*n_fors])

    end function

    !this is a wrapper for the linres_k function so that this function can be sent to k_integrate
    function func_24(k,n,normal)
        real(dp), intent(in) :: k(3)
        integer, intent(in) :: n
        real(dp), intent(in) :: normal(3)
        real(dp) :: func_24(n)

        real(dp), allocatable :: Xo(:,:,:,:,:)

        call linres_k(k,model,inp,Xo,times=times,normal=normal)
        func_24 = reshape(Xo,[inp%n_op1*3*n_gam*nEf*n_fors])

    end function

end program

module read
use constants
use mpi
implicit none

contains

subroutine read_Hr(n_wann,n_r,r_deg,rpts,Hr)
    !--------------------------------------------------------------------------
    !Reads the hamiltonian matrix elements in the Wannier basis outputted by
    !wannier 90.
    !
    !Args:
    !   Hr_file: the name of the wannier90 output file
    !
    !Returns:
    !   n_wann (integer): number of Wannier functions used
    !   n_r (integer): number of Wigner-Seitz grid points
    !   r_deg (integer(:)): degeneracies of the Wigner-Seitz grid points
    !   rpts (integer(:,:)): Wigner-Seitz grid points
    !   Hr (complex(:,:,:)): the Hamiltonian matrix elements stored as:
    !       the first index is the point number (as in rpts), the other two are
    !       orbital numbers
    !--------------------------------------------------------------------------

    integer, intent(out) :: n_wann
    integer, intent(out) :: n_r
    integer, intent(out), allocatable :: r_deg(:)
    integer, intent(out), allocatable :: rpts(:,:)
    complex(dp), allocatable, intent(out) :: Hr(:,:,:)

    integer :: u
    integer :: i
    integer :: nl
    integer :: stat
    integer :: r(3),r_curr(3)
    integer :: r_i
    integer :: orb1,orb2
    real(dp) :: val(2)

    open(newunit=u, file=Hr_file, status='old')

    read(u,*) 
    read(u,*) n_wann
    read(u,*) n_r

    allocate(r_deg(n_r))
    allocate(rpts(3,n_r))
    allocate(Hr(n_r,n_wann,n_wann))

    !read the degeneracies of the Wigner-Seitz grid points
    nl = n_r/15
    do i=1,nl
        read(u,*) r_deg(1+(i-1)*15:i*15)
    end do
    read(u,*) r_deg(nl*15+1:n_r)

    r_i = 0
    !reads the actual Hamiltonian and makes a list of all positions
    do 
        read(u,*,iostat=stat) r(:), orb1, orb2, val(:)
        if (stat /= 0) exit

        if (r_i == 0) then 
            r_i = 1
            r_curr = r
            rpts(:,r_i) = r
        endif 

        if (.not. all(r == r_curr)) then
            r_i = r_i + 1
            rpts(:,r_i) = r
            r_curr = r
        endif

        Hr(r_i,orb1,orb2) = cmplx(val(1),val(2))

    end do

    close(u)

end subroutine

subroutine read_Hr_para(n_wann,n_r,r_deg,rpts,Hr)
    !--------------------------------------------------------------------------
    !read_Hr for parallel execution. The first process reads it and sends it to
    !others.
    !--------------------------------------------------------------------------

    integer, intent(out) :: n_wann
    integer, intent(out) :: n_r
    integer, intent(out), allocatable :: r_deg(:)
    integer, intent(out), allocatable :: rpts(:,:)
    complex(dp), allocatable, intent(out) :: Hr(:,:,:)

    integer :: ierr,rank,ntasks

    call mpi_comm_rank(mpi_comm_world,rank,ierr)
    call mpi_comm_size(mpi_comm_world,ntasks,ierr)

    if (rank == 0) then
        call read_Hr(n_wann,n_r,r_deg,rpts,Hr)
    endif

    call mpi_bcast(n_wann,1,mpi_integer,0,mpi_comm_world,ierr)
    call mpi_bcast(n_r,1,mpi_integer,0,mpi_comm_world,ierr)
    
    !if not the root process then we have to allocate the arrays
    if (rank /= 0) then
        allocate(r_deg(n_r))
        allocate(rpts(3,n_r))
        allocate(Hr(n_r,n_wann,n_wann))
    endif

    call mpi_bcast(Hr,n_r*n_wann*n_wann,mpi_double_complex,0,mpi_comm_world,ierr)
    call mpi_bcast(r_deg,n_r,mpi_integer,0,mpi_comm_world,ierr)
    call mpi_bcast(rpts,n_r*3,mpi_integer,0,mpi_comm_world,ierr)

end subroutine



subroutine random_Hr(Hr)
    !--------------------------------------------------------------------------
    !Adds random numbers to each component of Hr
    !--------------------------------------------------------------------------
    complex(dp) :: Hr(:,:,:)

    integer :: n_r, n_wann
    real(dp) :: r
    integer :: i,n,m
    
    n_r = size(Hr,1)
    n_wann = size(Hr,2)

    call random_seed()

    do i=1,n_r
        do n=1,n_wann
            do m =1,n_wann
                call random_number(r)
                Hr(i,n,m) = Hr(i,n,m) + r*4.e-7
            end do
        end do
    end do

end subroutine

subroutine read_structure(latt_vecs)
    !--------------------------------------------------------------------------
    !Reads the lattice vectors from a POSCAR file
    !--------------------------------------------------------------------------

    real(dp) :: latt_vecs(3,3)

    real(dp) :: latt_const
    integer :: u

    open(newunit=u, file=struct_file, status='old')

    !skips the first line
    read(u,*)
    read(u,*) latt_const
    !reads the lattice vectors
    read(u,*) latt_vecs(:,1)
    read(u,*) latt_vecs(:,2)
    read(u,*) latt_vecs(:,3)

    latt_vecs = latt_vecs * latt_const
    
    close(u)

end subroutine

end module




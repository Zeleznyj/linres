module eval_k
use lapack95
use blas95
use mpi
use constants
use read, only: read_Hr, read_structure
use input
implicit none
private
public :: eigen, create_smat, mat_ele,create_Hk2, create_vk2, linres_k, she_inter_k


contains

subroutine create_Hk2(r_deg,rpts,Hr,k,Hk)
    !--------------------------------------------------------------------------
    !Creates the k-dependent Hamiltonian at point k by Fourrier transforming Hr
    !
    !Description:
    !   H_k(n,m) = sum_R exp(i*k*R)H_R(n,m)
    !
    !Notes:
    !   !!!!Only the lower diagonal part of Hk is calculated!!!!
    !
    !Args:
    !   r_deg: degeneracies of the Weigner-Seitz grid points 
    !   rpts: Weigner-Seitz grid points
    !   Hr: the Hamiltonian in the basis of Wannier functions
    !   k: k point
    !
    !Returns:
    !   Hk: the lower diagonal part of Hk
    !--------------------------------------------------------------------------

    integer, intent(in) :: r_deg(:)
    integer, intent(in) :: rpts(:,:)
    complex(dp),  intent(in) :: Hr(:,:,:)
    real(dp), intent(in) :: k(3)
    complex(dp), allocatable, intent(out) :: Hk(:,:)

    integer :: n_r !number of R points
    integer :: n_wann
    integer :: i,n,m
    complex(dp), allocatable :: exps_vec(:)
    real(dp) :: latt_vecs(3,3) !lattice vectors
    real(dp) :: r(3)

    n_r = size(Hr,1)
    n_wann = size(Hr,2)

    allocate(Hk(n_wann,n_wann))
    Hk(:,:) = 0_dp

    allocate(exps_vec(n_r))

    call read_structure(latt_vecs)

    !to speed up the calculation we first calculate exp(i*k*R) and then calculate the fourrier
    !transform as a dot product
    do i=1,n_r
        !express R in cartesian coordinates in the units of Ang
        r = rpts(1,i) * latt_vecs(:,1) + rpts(2,i) * latt_vecs(:,2) + rpts(3,i) * latt_vecs(:,3) 
        !the conjugate is here becase dotc also contains a conjg and we dont want that
        !has to be divided by r_deg, don't really know why
        exps_vec(i) = conjg(exp(ii*dot_product(r,k)) / r_deg(i))
    end do

    !only the lower diagonal part is calculated
    do m=1,n_wann
        do n=m, n_wann
            
            Hk(n,m) = dotc(exps_vec,Hr(:,n,m))

        end do
    end do

end subroutine

subroutine create_vk2(r_deg,rpts,Hr,k,vk,ind)
    !--------------------------------------------------------------------------
    !Creates the velocity operator at point k as a derivative of Hk
    !
    !Description:
    !   Very similar to how Hk is calculated
    !   v_k(n,m) = 1/hbar * \partial(Hk)\partial(k) = 
    !       = 1/hbar * sum_R exp(i*k*R)H_R(n,m) * i * R
    !   When ind is present only the ind component of the velocity operator
    !   is calculated otherwise all three components are calculated
    !
    !Args: (needs output from read_Hr)
    !   r_deg: Degeneracies of Weigner-Seitz grid points
    !   rpts: Weigner-Seitz grid points
    !   Hr: the Wannier Hamiltonian
    !   k: k point 
    !   ind (optional): when present, only this component of the v operator is 
    !       returned
    !
    !Returns:
    !   vk: the velocity operator at point k
    !--------------------------------------------------------------------------

    integer, intent(in) :: r_deg(:)
    integer, intent(in) :: rpts(:,:)
    complex(dp),  intent(in) :: Hr(:,:,:)
    real(dp), intent(in) :: k(3)
    integer, intent(in), optional :: ind
    complex(dp), allocatable, intent(out) :: vk(:,:,:)

    integer :: n_r
    integer :: n_wann
    integer :: i,j,n,m
    complex(dp), allocatable :: exps_vec(:)
    real(dp) :: latt_vecs(3,3)
    real(dp) :: r(3)

    n_r = size(Hr,1)
    n_wann = size(Hr,2)

    allocate(vk(n_wann,n_wann,3))
    vk(:,:,:) = 0_dp
    allocate(exps_vec(n_r))

    call read_structure(latt_vecs)

    !create the upper diagonal part of vk
    do j=1,3
        if (present(ind)) then !if ind is present and j/=ind skip to the next cycle
            if (ind /= j) cycle
        endif
        do i = 1,n_r
            r = rpts(1,i) * latt_vecs(:,1) + rpts(2,i) * latt_vecs(:,2) + rpts(3,i) * latt_vecs(:,3)
            exps_vec(i) = conjg(exp(ii*dot_product(r,k)) * ii * r(j) / r_deg(i))
        end do
        do m=1,n_wann
            do n=m, n_wann
                vk(n,m,j) = dotc(exps_vec,Hr(:,n,m))
            end do
        end do

        !use the fact the vk must be Hermitian to find the lower part
        do m=2,n_wann
            do n=1,m-1
                vk(n,m,j) = conjg(vk(m,n,j)) 
            end do
        end do
    end do

    vk = vk / hbar

end subroutine


subroutine eigen(A,w)
    !--------------------------------------------------------------------------
    !Finds eigenvalues and eigenvectors of a Hermitian matrix A.
    !
    !Note:!!! Tha matrix A is overwritten!!!
    !
    !Args:
    !   A(complex(:,:)): the matrix - assumes the lower diagonal part
    !
    !Returns:
    !   A: eigenvectors - stored as the columns of A
    !   w: eigenvalues
    !--------------------------------------------------------------------------

    complex(dp),intent(inout) :: A(:,:)
    real(dp), intent(out), allocatable :: w(:)

    integer :: n
    complex(dp), allocatable :: z(:,:)

    n = size(A,1)
    allocate(w(n))
    allocate(z(n,n))

    !call heevd(A,w,'V','L')
    call heevr(A,w,z=z,uplo='L')
    A=z

end subroutine

subroutine create_smat(n_wann,smat,atom,projs)
    !--------------------------------------------------------------------------
    !Defines the matrix of the spin-operator
    !
    !Notes: 
    !   Assumes that first half othe basis functions are spin-up and the other half
    !   are spin-down.
    !   dimensionless, i.e. S=sigma. Divide by 2 to get spin in the units of hbar
    !
    !Args:
    !   n_wann: magnitude of the Hamiltonian
    !   atom(optional): number of atom on which the spin-operator is projected
    !       if atom is not present, no projection is done
    !   projs(optional): must be present if atom is present. defines how the 
    !       wannier orbitals are localized, which defines how the projections are
    !       done. This is outputed by read_projs
    !
    !Returns:
    !   smat: all three components of the Hamiltonian
    !--------------------------------------------------------------------------

    integer, intent(in) :: n_wann
    complex(dp), allocatable, intent(out) :: smat(:,:,:)
    integer, optional, intent(in) :: atom
    type(projs_type), optional, intent(in) :: projs

    integer :: i,orb

    allocate(smat(n_wann,n_wann,3))
    smat(:,:,:) = 0._dp
    
    if ((.not. present(atom)) .or. (atom == 0)) then
    
        !sigma_x
        do i =1,n_wann/2
            smat(i,n_wann/2+i,1) = 1._dp
            smat(n_wann/2+i,i,1) = 1._dp
        end do

        !sigma_y
        do i =1,n_wann/2
            smat(i,n_wann/2+i,2) = (0._dp,-1._dp)
            smat(n_wann/2+i,i,2) = (0._dp,1._dp)
        end do

        !sigma_z
        do i =1,n_wann/2
            smat(i,i,3) = 1._dp 
            smat(n_wann/2+i,n_wann/2+i,3) = -1._dp 
        end do
    
    else
        !sigma_x
        do i =1,projs%n_orbs(atom)/2
            orb = projs%orbs(i,atom)
            smat(orb,n_wann/2+orb,1) = 1._dp
            smat(n_wann/2+orb,orb,1) = 1._dp
        end do

        !sigma_y
        do i =1,projs%n_orbs(atom)/2
            orb = projs%orbs(i,atom)
            smat(orb,n_wann/2+orb,2) = (0._dp,-1._dp)
            smat(n_wann/2+orb,orb,2) = (0._dp,1._dp)
        end do

        !sigma_z
        do i =1,projs%n_orbs(atom)/2
            orb = projs%orbs(i,atom)
            smat(orb,orb,3) = 1._dp 
            smat(n_wann/2+orb,n_wann/2+orb,3) = -1._dp 
        end do
    endif

end subroutine

subroutine mat_ele(mat,evecs,ele)
    !--------------------------------------------------------------------------
    !Calculates matrix elements of operator
    !
    !Args:
    !   mat: matrix of the operator
    !Returns:
    !   evecs: Matrix, which contains the eigenvectors in a row form, i.e., the
    !       rows of evecs are the eigenvectors.
    !
    !Note: Requires BLAS.
    !--------------------------------------------------------------------------

    complex(dp), intent(in) :: mat(:,:)
    complex(dp), intent(in) :: evecs(:,:)
    complex(dp), intent(out) :: ele(:,:)

    integer :: n_wann
    complex(dp), allocatable ::mat2(:,:)
    
    n_wann = size(mat,1)
    allocate(mat2(n_wann,n_wann))

    call zgemm('N','N',n_wann,n_wann,n_wann,(1.D0,0.D0),mat(:,:),n_wann,evecs(:,:),n_wann,(0.D0,0.D0),mat2(:,:),n_wann)
    call zgemm('C','N',n_wann,n_wann,n_wann,(1.D0,0.D0),evecs(:,:),n_wann,mat2(:,:),n_wann,(0.D0,0.D0),ele(:,:),n_wann)

end subroutine

subroutine linres_k(k,r_deg,rpts,Hr,inp,X,projs,times)
    !--------------------------------------------------------------------------
    !Evaluates the interband CISP at point k. When integrated over k, this
    !gives the interband cisp.
    !
    !Args;
    !   k: the k points
    !   r_deg: Degeneracies of Weigner-Seitz grid points
    !   rpts: Weigner-Seitz grid points
    !   Hr: the Wannier Hamiltonian
    !   gam: value of Gamma
    !   Ef: the Fermi level
    ! 
    !Returns:
    !   X: containts the cisp tensor
    !--------------------------------------------------------------------------


    real(dp), intent(in) :: k(3)
    integer, allocatable, intent(in) :: r_deg(:)
    integer, allocatable, intent(in) :: rpts(:,:)
    complex(dp), intent(in) :: Hr(:,:,:)
    type(input_type), intent(in) :: inp
    real(dp), intent(out), allocatable :: X(:,:,:,:,:)
    type(projs_type), intent(in), optional :: projs
    real(dp), optional, intent(inout) :: times(10,2)

    complex(dp), allocatable :: Hk(:,:)
    complex(dp), allocatable :: vk(:,:,:)
    complex(dp), allocatable :: smat(:,:,:)
    real(dp), allocatable :: w(:)
    complex(dp), allocatable :: vk_ele(:,:,:)
    complex(dp), allocatable :: op1_ele(:,:,:)
    integer :: n_wann
    integer :: n_gam
    integer :: n_projs
    integer, allocatable :: atoms(:)
    integer :: i,j,l,m,n
    real(dp) :: t
    real(dp), allocatable :: xo(:,:)

    !timing6<<<<<<<<<<<<<<<<<<<<
    if (present(times)) then
        t = mpi_wtime() 
        times(6,1) = times(6,1) + t
    endif
    !timing6>>>>>>>>>>>>>>>>>>>>

    n_gam = size(inp%gam)
    n_projs = max(1,inp%n_projs)
    allocate(X(3,3,n_gam,inp%n_even+inp%n_odd,n_projs))
    X = 0_dp

    !timing7<<<<<<<<<<<<<<<<<<<<
    if (present(times)) then
        t = mpi_wtime() 
        times(7,1) = times(7,1) + t
    endif
    !timing7>>>>>>>>>>>>>>>>>>>>

    call create_Hk2(r_deg,rpts,Hr,k,Hk)

    !timing7<<<<<<<<<<<<<<<<<<<<
    if (present(times)) then
        t = mpi_wtime() 
        times(7,2) = times(7,2) + t
    endif
    !timing7>>>>>>>>>>>>>>>>>>>>

    !timing8<<<<<<<<<<<<<<<<<<<<
    if (present(times)) then
        t = mpi_wtime() 
        times(8,1) = times(8,1) + t
    endif
    !timing8>>>>>>>>>>>>>>>>>>>>

    call eigen(Hk,w)

    !timing8<<<<<<<<<<<<<<<<<<<<
    if (present(times)) then
        t = mpi_wtime() 
        times(8,2) = times(8,2) + t
    endif
    !timing8>>>>>>>>>>>>>>>>>>>>

    n_wann = size(Hk,1)
    
    !timing1<<<<<<<<<<<<<<<<<<<<
    if (present(times)) then
        t = mpi_wtime() 
        times(1,1) = times(1,1) + t
    endif
    !timing1>>>>>>>>>>>>>>>>>>>>

    call create_vk2(r_deg,rpts,Hr,k,vk)

    !timing1<<<<<<<<<<<<<<<<<<<<
    if (present(times)) then
        t = mpi_wtime() 
        times(1,2) = times(1,2) + t
    endif
    !timing1>>>>>>>>>>>>>>>>>>>>

    allocate(vk_ele(n_wann,n_wann,3))
    allocate(op1_ele(n_wann,n_wann,n_projs*3))

    !timing2<<<<<<<<<<<<<<<<<<<<
    if (present(times)) then
        t = mpi_wtime() 
        times(2,1) = times(2,1) + t
    endif
    !timing2>>>>>>>>>>>>>>>>>>>>

    do i=1,3
        call mat_ele(vk(:,:,i),Hk,vk_ele(:,:,i))
    end do

    !timing2<<<<<<<<<<<<<<<<<<<<
    if (present(times)) then
        t = mpi_wtime() 
        times(2,2) = times(2,2) + t
    endif
    !timing2>>>>>>>>>>>>>>>>>>>>

    allocate(atoms(n_projs))
    if (inp%n_projs == 0) then
        atoms(1) = 0
    else
        atoms = inp%atoms
    endif

    if (inp%linres == 'cisp') then

        !a loop over the atom projections
        do n=1,n_projs

            !timing3<<<<<<<<<<<<<<<<<<<<
            if (present(times)) then
                t = mpi_wtime() 
                times(3,1) = times(3,1) + t
            endif
            !timing3>>>>>>>>>>>>>>>>>>>>

            call create_smat(n_wann,smat,atoms(n),projs)

            !timing3<<<<<<<<<<<<<<<<<<<<
            if (present(times)) then
                t = mpi_wtime() 
                times(3,2) = times(3,2) + t
            endif
            !timing3>>>>>>>>>>>>>>>>>>>>

            !timing4<<<<<<<<<<<<<<<<<<<<
            if (present(times)) then
                t = mpi_wtime() 
                times(4,1) = times(4,1) + t
            endif
            !timing4>>>>>>>>>>>>>>>>>>>>

            !loops over the components of the cisp tensor
            do i =1,3
                call mat_ele(smat(:,:,i),Hk,op1_ele(:,:,(n-1)*3+i))
            end do

            !timing4<<<<<<<<<<<<<<<<<<<<
            if (present(times)) then
                t = mpi_wtime() 
                times(4,2) = times(4,2) + t
            endif
            !timing4>>>>>>>>>>>>>>>>>>>>

        end do

    else if (inp%linres == 'cond') then
        op1_ele = vk_ele
    else
        write(*,*) inp%linres, 'is a wrong switch'
        stop 'wrong switch'
    endif

    !timing5<<<<<<<<<<<<<<<<<<<<
    if (present(times)) then
        t = mpi_wtime() 
        times(5,1) = times(5,1) + t
    endif
    !timing5>>>>>>>>>>>>>>>>>>>>

    allocate(xo(n_projs*3,3))
    !a loop over all the even formulas
    do m=1,inp%n_even
        !for this formula, the gamma dependence is 1/Gamma so we don't have to calculate for
        !all gammas
        if (inp%for_even(m) == 1) then
            xo = even_eval(inp%gam(1),inp%Ef,w,op1_ele,vk_ele,inp%for_even(m),inp%eps)
            do i=1,3
                do j=1,3
                    do n=1,n_projs
                        X(i,j,1,m,n) = xo((n-1)*3+i,j)
                    end do
                end do
            end do
            do l=2,n_gam
                do i=1,3; do j=1,3
                    do n=1,n_projs
                        X(i,j,l,m,n) = X(i,j,1,m,n) * inp%gam(1) / inp%gam(l)
                    end do
                end do; end do
            end do

        !for other formulas we loop over gamma
        else
            do l=1,n_gam
                xo = even_eval(inp%gam(l),inp%Ef,w,op1_ele,vk_ele,inp%for_even(m),inp%eps)
                do i=1,3
                    do j=1,3
                        do n=1,n_projs
                            X(i,j,l,m,n) = xo((n-1)*3+i,j)
                        end do
                    end do
                end do
            end do
        endif
    end do

    !a loop over all the odd formulas
    do m=1,inp%n_odd
        !a loop over gamma values
        do l=1,n_gam
            xo = odd_eval(inp%gam(l),inp%Ef,w,op1_ele,vk_ele, inp%for_odd(m))
            do i=1,3; do j=1,3
                do n=1,n_projs
                    X(i,j,l,m+inp%n_even,n) = xo((n-1)*3+i,j)
                end do
            end do; end do
        end do
    end do

    !timing5<<<<<<<<<<<<<<<<<<<<
    if (present(times)) then
        t = mpi_wtime() 
        times(5,2) = times(5,2) + t
    endif
    !timing5>>>>>>>>>>>>>>>>>>>>

    !timing6<<<<<<<<<<<<<<<<<<<<
    if (present(times)) then
        t = mpi_wtime() 
        times(6,2) = times(6,2) + t
    endif
    !timing6>>>>>>>>>>>>>>>>>>>>

end subroutine

subroutine she_inter_k(k,r_deg,rpts,Hr,inp,X)
    !--------------------------------------------------------------------------
    !Calcualates the interband spin-hall effect at point k
    !
    !Description:
    !   similar to cisp_inter, only instead of spin operator, the spin-current
    !   operator is used, defined as Sv_ij = 1/2 S_i*v_j + v_j*S_i 

    !Args:
    !   k: the k points
    !   r_deg: Degeneracies of Weigner-Seitz grid points
    !   rpts: Weigner-Seitz grid points
    !   Hr: the Wannier Hamiltonian
    !   gam: value of Gamma
    !   Ef: the Fermi level
    ! 
    !Returns:
    !   X: containts the she tensor at k point k
    !--------------------------------------------------------------------------
    real(dp), intent(in) :: k(3)
    integer, allocatable, intent(in) :: r_deg(:)
    integer, allocatable, intent(in) :: rpts(:,:)
    complex(dp), intent(in) :: Hr(:,:,:)
    type(input_type), intent(in) :: inp
    real(dp), intent(out), allocatable :: X(:,:,:,:,:)

    complex(dp), allocatable :: Hk(:,:)
    complex(dp), allocatable :: vk(:,:,:)
    complex(dp), allocatable :: smat(:,:,:)
    complex(dp), allocatable :: svmat(:,:)
    real(dp), allocatable :: w(:)
    complex(dp), allocatable :: vk_ele(:,:,:)
    complex(dp), allocatable :: sv_ele(:,:,:)
    integer :: i,j,l,m,n
    integer :: n_wann
    integer :: n_gam
    real(dp) :: xo(9,3)

    n_gam = size(inp%gam)
    allocate(X(3,3,3,n_gam,inp%n_even+inp%n_odd))
    X = 0_dp
        
    call create_Hk2(r_deg,rpts,Hr,k,Hk)

    call eigen(Hk,w)

    n_wann = size(Hk,1)

    allocate(svmat(n_wann,n_wann))
    allocate(vk_ele(n_wann,n_wann,3))
    allocate(sv_ele(n_wann,n_wann,9))

    call create_smat(n_wann,smat)

    call create_vk2(r_deg,rpts,Hr,k,vk)

    do i=1,3
        do j=1,3
            !calculates 1/2 of anticommutator of s and v
            call gemm(vk(:,:,j),smat(:,:,i),svmat,alpha=dcmplx(0.5_dp),beta=dcmplx(0))
            call gemm(smat(:,:,i),vk(:,:,j),svmat,alpha=dcmplx(0.5_dp),beta=dcmplx(1))
            call mat_ele(svmat,Hk,sv_ele(:,:,3*(i-1)+j))
        end do
    end do

    do l=1,3
        call mat_ele(vk(:,:,l),Hk,vk_ele(:,:,l))
    end do

    do n=1,inp%n_even
        if (inp%for_even(n) == 1) then
            xo  = even_eval(inp%gam(1),inp%Ef,w,sv_ele,vk_ele,inp%for_even(n),inp%eps)
            do i = 1,3; do j =1,3; do l = 1,3
                X(i,j,l,1,n) = xo(3*(i-1)+j,l)
            end do; end do; end do
            do m=1,n_gam
                do i = 1,3; do j =1,3; do l = 1,3
                    X(i,j,l,m,n) = X(i,j,l,1,n) * inp%gam(1) / inp%gam(m)
                end do; end do; end do
            end do
        else
            do m=1,n_gam
                xo  = even_eval(inp%gam(m),inp%Ef,w,sv_ele,vk_ele,inp%for_even(n),inp%eps)
                do i = 1,3; do j =1,3; do l = 1,3
                    X(i,j,l,m,n) = xo(3*(i-1)+j,l)
                end do; end do; end do
            end do
        endif
    end do

    do n=1,inp%n_odd
        do m=1,n_gam
            xo  = odd_eval(inp%gam(m),inp%Ef,w,sv_ele,vk_ele,inp%for_odd(n))
            do i = 1,3; do j =1,3; do l = 1,3
                X(i,j,l,m,n+inp%n_even) = xo(3*(i-1)+j,l)
            end do; end do; end do
        end do
    end do

end subroutine

function even_eval(gam,Ef,w,mat1,mat2,formula,eps) result(x)
    !--------------------------------------------------------------------------
    !Evaluates the interband linear response formula at point k.
    !--------------------------------------------------------------------------

    real(dp), intent(in) :: gam
    real(dp), intent(in) :: Ef
    real(dp), intent(in) :: w(:)
    complex(dp), intent(in) :: mat1(:,:,:)
    complex(dp), intent(in) :: mat2(:,:,:)
    integer, intent(in) :: formula
    real(dp), intent(in), optional :: eps

    real(dp), allocatable :: x(:,:)

    integer :: i,j,n,m,n_wann
    integer :: nmat1,nmat2
    real(dp) :: f
    complex(dp), allocatable :: vec1(:),vec2(:),vec3(:),vec4(:)
    complex(dp), allocatable :: mat3(:,:)
    real(dp) :: t(5,2),tt
    integer, allocatable :: order(:)

    t(1,1) = mpi_wtime()
    n_wann = size(w)
    allocate(vec1(n_wann**2),vec2(n_wann**2),vec3(n_wann**2),vec4(n_wann**2))
    allocate(mat3(n_wann,n_wann))

    nmat1 = size(mat1,3)
    nmat2 = size(mat2,3)

    if (.not. allocated(x)) then
        allocate(x(nmat1,nmat2))
    endif
    x = 0._dp

    if (formula == 1) then
        if (.not. present(eps)) stop 'you must provide epsilon'
        do n=1,n_wann
            do i=1,nmat1
                do j=1,nmat2
                    x(i,j) = x(i,j) + mat1(n,n,i) * mat2(n,n,j) * eps / ( eps**2 + (w(n)-Ef)**2 ) / pi
                end do
            end do
        end do
        x = x * (-eele) * hbar / (2*gam)
    elseif (formula == 2) then
        do n=1,n_wann
            do m=1,n_wann
                f = gam**2 / ( ((Ef-w(n))**2 + gam**2) * ((Ef-w(m))**2 + gam**2) )
                do i=1,nmat1
                    do j=1,nmat2
                        x(i,j) = x(i,j) + dble(mat1(n,m,i)*mat2(m,n,j)) * f
                    end do
                end do
            end do
        end do
        x = x * (-eele)*hbar/pi

    !just some testing switch
    elseif (formula == 21) then

        tt = mpi_wtime()
        t(2,1) = t(2,1) + tt
        do n=1,n_wann
            do m=1,n_wann
                mat3(n,m) =  gam**2 / ( ((Ef-w(n))**2 + gam**2) * ((Ef-w(m))**2 + gam**2) )
            end do
        end do

        allocate(order(n_wann**2))
        do n=1,n_wann**2
            order=n_wann**2+1-n
        end do
        vec3 = reshape(mat3,[n_wann**2])
        tt = mpi_wtime()
        t(2,2) = t(2,2) + tt

        do i=1,nmat1
            do j=1,nmat2

                tt = mpi_wtime()
                t(3,1) = t(3,1) + tt
                vec1 = reshape(mat1(:,:,i),[n_wann**2])
                vec2 = reshape(mat2(:,:,j),[n_wann**2],order=order)
                tt = mpi_wtime()
                t(3,2) = t(3,2) + tt

                tt = mpi_wtime()
                t(4,1) = t(4,1) + tt
                call vzmul(n_wann**2,vec2,vec3,vec4)
                x(i,j) = dotu(vec1,vec4)
                tt = mpi_wtime()
                t(4,2) = t(4,2) + tt

            end do
        end do

        write(*,*) 'mat3', t(2,2)-t(2,1)
        write(*,*) 'reshape', t(3,2)-t(3,1)
        write(*,*) 'eval', t(4,2)-t(4,1)
        x = x * eele*hbar/pi

    !just some testing switch
    elseif (formula == 22) then

!        t(2,1) = mpi_wtime()
        do n=1,n_wann
            do m=1,n_wann
                mat3(n,m) =  gam**2 / ( ((Ef-w(n))**2 + gam**2) * ((Ef-w(m))**2 + gam**2) )
            end do
        end do

!        t(2,2) = mpi_wtime()

    !just some testing switch
        t(3,1) = mpi_wtime()
        write(*,*) nmat1,nmat2
        do i=1,nmat1
            do j=1,nmat2

                do n=1,n_wann
                    do m=1,n_wann
                        x(i,j) = x(i,j) + mat1(n,m,i)*mat2(m,n,j)*mat3(n,m)
                    end do
                end do

            end do
        end do
        t(3,2) = mpi_wtime()

        x = x * eele*hbar/pi
    elseif (formula /= 0) then
        stop 'wrong intraband switch'
    endif


end function


function odd_eval(gam,Ef,w,mat1,mat2,formula) result(x)
    !--------------------------------------------------------------------------
    !Evaluates the interband linear response formula at point k.
    !
    !Description:
    !   The expression evaluated is from Phys. Rev. B 91, 134402 (2015), Eq. 4:
    !   2e\hbar \sum_{n\neq m} Im(mat1_nm * mat2_mn) (gam**2-(E_kn-E_km)**2)
    !       / ((E_kn-E_km)**2+gam**2) ; for n, m such that E_kn < Ef and E_km> Ef
    !   This is equivalent to: 

    !   e\hbar \sum_{n\neq m} Im(mat1_nm * mat2_nm)(gam**2-(E_kn-E_km)**2)
    !       / ((E_kn-E_km)**2+gam**2) * (f_kn-f_km)
    !   and also to:
    !   2e\hbar \sum_{n\neq m} Im(mat1_nm * mat2_nm) (gam**2-(E_kn-E_km)**2)
    !       / ((E_kn-E_km)**2+gam**2) * f_kn
    !
    !Args:
    !   gam: value of Gamma
    !   Ef: the Fermi level
    !   w: the eigenvalues
    !   mat1: matrix elements of operator 1
    !   mat2: matrix elements of operator 2
    !
    !Returns:
    !   x: the result
    !--------------------------------------------------------------------------

    real(dp), intent(in) :: gam
    real(dp), intent(in) :: Ef
    real(dp), intent(in) :: w(:)
    complex(dp), intent(in) :: mat1(:,:,:)
    complex(dp), intent(in) :: mat2(:,:,:)
    integer, intent(in) :: formula

    real(dp), allocatable :: x(:,:)

    integer :: n_wann
    integer :: n,m,i,j
    integer :: nmat1,nmat2
    real(dp) :: f,f2,f3

    n_wann = size(w)

    nmat1 = size(mat1,3)
    nmat2 = size(mat2,3)

    allocate(x(nmat1,nmat2))

    x = 0._dp

    if (formula == 1) then
        do n=1,n_wann
            do m=1,n_wann
                if ( n /= m) then
                    if ((w(n) < Ef .and. w(m) > Ef)) then
                        f =  (-( w(n) - w(m) ) ** 2.D0 - gam ** 2.D0 ) / ( ( ( w(n) - w(m) ) ** 2.D0 + gam ** 2.D0 ) ** 2.D0 )
                        do i=1,nmat1
                            do j=1,nmat2
                                x(i,j) = x(i,j) + aimag(mat1(n,m,i)*mat2(m,n,j)) * f 
                            end do
                        end do
                    end if
                endif
            end do
        end do
        x = x * 2
        x = x * eele * hbar
    elseif (formula == 2) then
        do n=1,n_wann
            do m=1,n_wann
                if ( n /= m) then
                    f =  gam * (w(m)-w(n)) / ( ((Ef-w(n))**2 + gam**2) * ((Ef-w(m))**2 + gam**2) )
                    f2 = 2 * gam / ( (w(n)-w(m)) * ((Ef-w(m))**2 + gam**2) )
                    f3 = 2 / (w(n)-w(m))**2 * aimag(log((w(m)-Ef-ii*gam) / (w(n)-Ef-ii*gam)))
                    do i=1,nmat1
                        do j=1,nmat2
                            x(i,j) = x(i,j) + aimag(mat1(n,m,i)*mat2(m,n,j)) * (f + f2 + f3) 
                        end do
                    end do 
                endif
            end do
        end do
        x = x * eele * hbar / (2*pi)
    elseif (formula /= 0) then
        stop 'wrong interband switch'
    endif
        
end function


function inter_eval2(gam,Ef,w,mat1,mat2) result(x)
    !--------------------------------------------------------------------------
    !Same as inter_eval, except it evaluates the formula:
    !   2e\hbar \sum_{n\neq m} Im(mat1_nm * mat2_nm) (gam**2-(E_kn-E_km)**2)
    !       / ((E_kn-E_km)**2+gam**2) * f_kn
    !--------------------------------------------------------------------------

    real(dp), intent(in) :: gam
    real(dp), intent(in) :: Ef
    real(dp), intent(in) :: w(:)
    complex(dp), intent(in) :: mat1(:,:)
    complex(dp), intent(in) :: mat2(:,:)

    real(dp) :: x

    integer :: n_wann
    integer :: n,m
    real(dp) :: f

    n_wann = size(w)

    x = 0._dp
    do n=1,n_wann
        do m=1,n_wann
            if ( n /= m) then

                if (w(n) < Ef) then
                    f =  (( w(n) - w(m) ) ** 2.D0 - gam ** 2.D0 ) / ( ( w(n) - w(m) ) ** 2.D0 + gam ** 2.D0 ) ** 2.D0
                    x = x + aimag(mat1(n,m)*mat2(m,n)) * f 
                end if

            endif
        end do
    end do

    x = x * 2
    x = x * eele * hbar

end function



end module


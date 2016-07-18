module sot_lib
use lapack95
use blas95
implicit none
private
public :: read_Hr, eigen, create_smat, mat_ele,create_Hk2, create_vk2, cisp_inter_k, random_Hr

integer, parameter:: dp=kind(0.d0)
complex(dp), parameter :: ii = dcmplx(0_dp,1_dp)

contains

subroutine read_Hr(Hr_file,n_wann,n_r,r_deg,rpts,Hr)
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

    character(len=100), intent(in) :: Hr_file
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

subroutine create_Hk2(r_deg,rpts,Hr,k,Hk)
    !--------------------------------------------------------------------------
    !Creates the k-dependent Hamiltonian at point k by Fourrier transforming Hr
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

    integer :: n_r
    integer :: n_wann
    integer :: i,n,m

    complex(dp), allocatable :: exps_vec(:)

    n_r = size(Hr,1)
    n_wann = size(Hr,2)

    allocate(Hk(n_wann,n_wann))
    Hk(:,:) = 0_dp

    allocate(exps_vec(n_r))

    do i=1,n_r
        exps_vec(i) = conjg(exp(ii*dot_product(rpts(:,i),k)) / r_deg(i))
    end do

    do m=1,n_wann
        do n=m, n_wann
            
            Hk(n,m) = dotc(exps_vec,Hr(:,n,m))

        end do
    end do

end subroutine

subroutine create_vk2(r_deg,rpts,Hr,k,vk,ind)
    !--------------------------------------------------------------------------
    !Creates the k-dependent Hamiltonian at point k by Fourrier transforming Hr
    !
    !When ind is present it outputs only the ind component of the velocity operator
    !otherwise it outputs all three components.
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

    n_r = size(Hr,1)
    n_wann = size(Hr,2)

    allocate(vk(n_wann,n_wann,3))
    vk(:,:,:) = 0_dp
    allocate(exps_vec(n_r))

    !create the upper diagonal part of vk
    do j=1,3
        if (present(ind)) then
            if (ind /= j) cycle
        endif
        do i = 1,n_r
            exps_vec(i) = conjg(exp(ii*dot_product(rpts(:,i),k)) * ii * rpts(j,i) / r_deg(i))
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

    n = size(A,1)
    allocate(w(n))

    call heevd(A,w,'V','L')

end subroutine

subroutine create_smat(n_wann,smat,proj)
    !--------------------------------------------------------------------------
    !Defines the matrix of the spin-operator
    !
    !Assumes that first half othe basis functions are spin-up and the other half
    !are spin-down
    !
    !Args:
    !   n_wann: magnitude of the Hamiltonian
    !Returns:
    !   smat: all three components of the Hamiltonian
    !--------------------------------------------------------------------------

    integer, intent(in) :: n_wann
    complex(dp), allocatable, intent(out) :: smat(:,:,:)
    integer, optional, intent(in) :: proj

    integer :: p
    integer :: i

    allocate(smat(n_wann,n_wann,3))
    smat(:,:,:) = 0._dp
    
    if (.not. present(proj)) then
        p = -1
    else
        p = proj
        stop 'not implemented'
    endif
    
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
    complex(dp), intent(out), allocatable :: ele(:,:)

    integer :: n_wann
    complex(dp), allocatable ::mat2(:,:)
    
    n_wann = size(mat,1)
    allocate(mat2(n_wann,n_wann))
    allocate(ele(n_wann,n_wann))

    call zgemm('N','N',n_wann,n_wann,n_wann,(1.D0,0.D0),mat(:,:),n_wann,evecs(:,:),n_wann,(0.D0,0.D0),mat2(:,:),n_wann)
    call zgemm('C','N',n_wann,n_wann,n_wann,(1.D0,0.D0),evecs(:,:),n_wann,mat2(:,:),n_wann,(0.D0,0.D0),ele(:,:),n_wann)

end subroutine

subroutine cisp_inter_k(k,r_deg,rpts,Hr,gam,Ef,X,ind2,ind1)
    !--------------------------------------------------------------------------
    !Evaluates the interband CISP at point k. When integrated over k, this
    !gives the interband cisp.
    !
    !Notes:
    !If ind2 and ind1 are not present, the whole tensor is calculated.
    !If ind2 and ind1 are present then only X(ind1,ind2) are caclulated.
    !If ind2 is present and ind1 is not, then X(:,ind2) is calculated. This
    !   takes almost the same amount of time as calculating just one component.

    !Args;
    !   k: the k points
    !   r_deg: Degeneracies of Weigner-Seitz grid points
    !   rpts: Weigner-Seitz grid points
    !   Hr: the Wannier Hamiltonian
    !   gam: value of Gamma
    !   Ef: the Fermi level
    !   X: containts the cisp tensor
    !   ind2(optional): second index of the tensor
    !   ind1(optional): first index of the tensor
    ! 
    !Returns:
    !   X: containts the cisp tensor
    !--------------------------------------------------------------------------


    real(dp), intent(in) :: k(3)
    integer, allocatable, intent(in) :: r_deg(:)
    integer, allocatable, intent(in) :: rpts(:,:)
    complex(dp), intent(in) :: Hr(:,:,:)
    real(dp), intent(in) :: gam
    real(dp), intent(in) :: Ef
    real(dp), intent(out) :: X(3,3)
    integer, optional, intent(in) :: ind1, ind2

    complex(dp), allocatable :: Hk(:,:)
    complex(dp), allocatable :: vk(:,:,:)
    complex(dp), allocatable :: smat(:,:,:)
    real(dp), allocatable :: w(:)
    complex(dp), allocatable :: vk_ele(:,:)
    complex(dp), allocatable :: s_ele(:,:)
    integer :: n_wann

    integer :: i,j

    X(:,:) = 0_dp

        
    call create_Hk2(r_deg,rpts,Hr,k,Hk)

    call eigen(Hk,w)

    n_wann = size(Hk,1)

    call create_smat(n_wann,smat)

    !if ind1 and ind2 are present calculate only the corresponding index.
    if (present(ind1) .and. present(ind2)) then

        call create_vk2(r_deg,rpts,Hr,k,vk,ind2)

        call mat_ele(vk(:,:,ind2),Hk,vk_ele)
        call mat_ele(smat(:,:,ind1),Hk,s_ele)

        X(ind1,ind2) = cisp_inter_eval(gam,Ef,w,s_ele,vk_ele)

    else
        !if only ind2 is present then X(:,ind2) is calculated
        if (present(ind2)) then

             call create_vk2(r_deg,rpts,Hr,k,vk,ind2)
             call mat_ele(vk(:,:,ind2),Hk,vk_ele)

             do i=1,3
                 call mat_ele(smat(:,:,i),Hk,s_ele)
                 X(i,ind2) = cisp_inter_eval(gam,Ef,w,s_ele,vk_ele)
             end do

        else
            !if ind2 and ind1 are not present calculate the whole tensor
            call create_vk2(r_deg,rpts,Hr,k,vk)
            do i =1,3
                do j=1,3

                    call mat_ele(vk(:,:,j),Hk,vk_ele)
                    call mat_ele(smat(:,:,i),Hk,s_ele)

                    X(i,j) = cisp_inter_eval(gam,Ef,w,s_ele,vk_ele)

                end do
            end do

        endif
    endif

end subroutine

function cisp_inter_eval(gam,Ef,w,s_ele,vk_ele) result(x)
    !--------------------------------------------------------------------------
    !Evaluates the cisp at point k. This function is needed by cisp_inter_k
    !--------------------------------------------------------------------------

    real(dp), intent(in) :: gam
    real(dp), intent(in) :: Ef
    real(dp), intent(in) :: w(:)
    complex(dp), intent(in) :: s_ele(:,:)
    complex(dp), intent(in) :: vk_ele(:,:)

    real(dp) :: x

    integer :: n_wann
    integer :: n,m
    real(dp) :: f_d,f

    n_wann = size(w)

    x = 0._dp
    do n=1,n_wann
        do m=1,n_wann
            if ( n /= m) then

                if ((w(n) > Ef .and. w(m) < Ef) .or. (w(n) < Ef .and. w(m) > Ef)) then
                    if (w(n) > Ef .and. w(m) < Ef) f_d = -1._dp
                    if (w(n) < Ef .and. w(m) > Ef) f_d = 1._dp
                    f =  (( w(n) - w(m) ) ** 2.D0 - gam ** 2.D0 ) / ( ( w(n) - w(m) ) ** 2.D0 + gam ** 2.D0 ) ** 2.D0
                    x = x + aimag(s_ele(n,m)*vk_ele(m,n)) * f * f_d
                end if

            endif
        end do
    end do

end function

end module


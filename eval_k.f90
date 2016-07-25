module eval_k
use lapack95
use blas95
use constants
use read, only: read_Hr, read_structure
implicit none
private
public :: eigen, create_smat, mat_ele,create_Hk2, create_vk2, cisp_inter_k, she_inter_k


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

    n = size(A,1)
    allocate(w(n))

    call heevd(A,w,'V','L')

end subroutine

subroutine create_smat(n_wann,smat,proj)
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
    !
    !Args;
    !   k: the k points
    !   r_deg: Degeneracies of Weigner-Seitz grid points
    !   rpts: Weigner-Seitz grid points
    !   Hr: the Wannier Hamiltonian
    !   gam: value of Gamma
    !   Ef: the Fermi level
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

        X(ind1,ind2) = inter_eval(gam,Ef,w,s_ele,vk_ele)

    else
        !if only ind2 is present then X(:,ind2) is calculated
        if (present(ind2)) then

             call create_vk2(r_deg,rpts,Hr,k,vk,ind2)
             call mat_ele(vk(:,:,ind2),Hk,vk_ele)

             do i=1,3
                 call mat_ele(smat(:,:,i),Hk,s_ele)
                 X(i,ind2) = inter_eval(gam,Ef,w,s_ele,vk_ele)
             end do

        else
            !if ind2 and ind1 are not present calculate the whole tensor
            call create_vk2(r_deg,rpts,Hr,k,vk)
            do i =1,3
                do j=1,3

                    call mat_ele(vk(:,:,j),Hk,vk_ele)
                    call mat_ele(smat(:,:,i),Hk,s_ele)

                    X(i,j) = inter_eval(gam,Ef,w,s_ele,vk_ele)

                end do
            end do

        endif
    endif

end subroutine

subroutine she_inter_k(k,r_deg,rpts,Hr,gam,Ef,X)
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
    real(dp), intent(in) :: gam
    real(dp), intent(in) :: Ef
    real(dp), intent(out) :: X(3,3,3)

    complex(dp), allocatable :: Hk(:,:)
    complex(dp), allocatable :: vk(:,:,:)
    complex(dp), allocatable :: smat(:,:,:)
    complex(dp), allocatable :: svmat(:,:)
    real(dp), allocatable :: w(:)
    complex(dp), allocatable :: vk_ele(:,:)
    complex(dp), allocatable :: sv_ele(:,:)
    integer :: i,j,l
    integer :: n_wann

    X(:,:,:) = 0_dp
        
    call create_Hk2(r_deg,rpts,Hr,k,Hk)

    call eigen(Hk,w)

    n_wann = size(Hk,1)

    allocate(svmat(n_wann,n_wann))

    call create_smat(n_wann,smat)

    call create_vk2(r_deg,rpts,Hr,k,vk)

    do i=1,3
        do j=1,3
            !calculates 1/2 of anticommutator of s and v
            call gemm(vk(:,:,j),smat(:,:,i),svmat,alpha=dcmplx(0.5_dp),beta=dcmplx(0))
            call gemm(smat(:,:,i),vk(:,:,j),svmat,alpha=dcmplx(0.5_dp),beta=dcmplx(1))
            call mat_ele(svmat,Hk,sv_ele)
            do l=1,3
                call mat_ele(vk(:,:,l),Hk,vk_ele)
                X(i,j,l) = inter_eval(gam,Ef,w,sv_ele,vk_ele)
            end do
        end do
    end do

end subroutine

function inter_eval(gam,Ef,w,mat1,mat2) result(x)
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

                if ((w(n) < Ef .and. w(m) > Ef)) then
                    f =  (( w(n) - w(m) ) ** 2.D0 - gam ** 2.D0 ) / ( ( ( w(n) - w(m) ) ** 2.D0 + gam ** 2.D0 ) ** 2.D0 )
                    x = x + aimag(mat1(n,m)*mat2(m,n)) * f 
                end if

            endif
        end do
    end do

    x = x * 2
    x = x * eele * hbar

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


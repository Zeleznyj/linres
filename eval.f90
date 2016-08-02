!This module is not used anywhere
module eval
use constants
use read, only: read_Hr, read_structure
use eval_k, only: cisp_inter_k, she_inter_k
use k_integrate, only: cross_product,integrate_sum_1uc,integrate_sum_1uc_para

implicit none
private
public cisp_inter, she_inter, she_inter_para

contains

function cisp_inter(nk,gam,Ef,ind2,ind1)
    !--------------------------------------------------------------------------
    !This evaluates the interband CISP using a Wannier Hamiltonian.
    !
    !Description:
    !   The Hamiltonian is read from file wannier90_hr.dat
    !   lattice vectors are read from file POSCAR
    !   The formula used is Phys. Rev. B 91, 134402 (2015), Eq. 4
    !
    !Args:
    !   nk(integer(3)): number of k points
    !   gam: the value of Gamma 
    !   Ef: the Fermi level
    !   ind2(optional): second index of the tensor
    !   ind1(optional): first index of the tensor
    !
    !Notes:
    !   If ind2 and ind1 are present, then X(ind1,ind2) is calculated.
    !   If none are present, then the whole tensor is calculated.
    !--------------------------------------------------------------------------

    real(dp) :: cisp_inter(3,3)
    integer, intent(in) :: nk(3)
    real(dp), intent(in) :: gam
    real(dp), intent(in) :: Ef
    integer, optional :: ind1,ind2

    integer :: n_wann
    integer :: n_r
    integer, allocatable :: r_deg(:)
    integer, allocatable :: rpts(:,:)
    complex(dp), allocatable :: Hr(:,:,:)
    real(dp) :: latt_vecs(3,3)
    real(dp) :: res(1)
    real(dp) :: vol_rs

    call read_Hr(n_wann,n_r,r_deg,rpts,Hr)

    call read_structure(latt_vecs)

    !volume of the unit cell in real space
    vol_rs = dot_product(latt_vecs(:,1),cross_product(latt_vecs(:,2),latt_vecs(:,3)))

    cisp_inter(:,:) = 0._dp

    if (present(ind1) .and. .not. present(ind2)) then
        stop 'if ind1 is present then ind2 has to be present too'
    end if

    if (present(ind2) .and. .not. present(ind1)) then
        stop 'if ind2 is present then ind1 has to be present too'
    end if

    if (present(ind1) .and. present(ind2)) then

        !integrate using integrate_sum_1uc
        res = integrate_sum_1uc(func12,1,nk,latt_vecs)
        cisp_inter(ind1,ind2) = res(1)

    else

        !integrate using integrate_sum_1uc
        cisp_inter = reshape(integrate_sum_1uc(func,9,nk,latt_vecs),[3,3])

    endif

    cisp_inter = cisp_inter * vol_rs / (2*pi)**3 

    contains 

        !wrappers for the cisp_inter_k function so that it can be passed to integrate_sum_1uc

        function func(k,n)
            real(dp), intent(in) :: k(3)
            integer, intent(in) :: n
            real(dp) :: func(n)

            real(dp) :: Xo(3,3)

            call cisp_inter_k(k,r_deg,rpts,Hr,gam,Ef,Xo)
            func = reshape(Xo,[9])

        end function

        function func12(k,n)
            real(dp), intent(in) :: k(3)
            integer, intent(in) :: n
            real(dp) :: func12(n)

            real(dp) :: Xo(3,3)

            call cisp_inter_k(k,r_deg,rpts,Hr,gam,Ef,Xo,ind2,ind1)
            func12 = Xo(ind1,ind2)

        end function

end function

function she_inter(nk,gam,Ef)
    !--------------------------------------------------------------------------
    !Evaluates the interband spin-hall effect
    !
    !Description:
    !   The Hamiltonian is read from file wannier90_hr.dat
    !   lattice vectors are read from file POSCAR
    !   The formula used is Phys. Rev. B 91, 134402 (2015), Eq. 4
    !
    !Args:
    !   nk(integer(3)): number of k points
    !   gam: the value of Gamma 
    !   Ef: the Fermi level
    !--------------------------------------------------------------------------
    real(dp) :: she_inter(3,3,3)
    integer, intent(in) :: nk(3)
    real(dp), intent(in) :: gam
    real(dp), intent(in) :: Ef

    integer :: n_wann
    integer :: n_r
    integer, allocatable :: r_deg(:)
    integer, allocatable :: rpts(:,:)
    complex(dp), allocatable :: Hr(:,:,:)
    real(dp) :: latt_vecs(3,3)

    call read_Hr(n_wann,n_r,r_deg,rpts,Hr)

    call read_structure(latt_vecs)

    she_inter = 0

    she_inter = reshape(integrate_sum_1uc(func,27,nk,latt_vecs),[3,3,3])
    she_inter = she_inter / (2*pi)**3

    contains

        function func(k,n)
            real(dp), intent(in) :: k(3)
            integer, intent(in) :: n
            real(dp) :: func(n)

            real(dp) :: Xo(3,3,3)
            
            call she_inter_k(k,r_deg,rpts,Hr,gam,Ef,Xo)
            func = reshape(Xo,[27])

        end function

end function

function she_inter_para(nk,gam,Ef,rank)
    !--------------------------------------------------------------------------
    !Evaluates the interband spin-hall effect
    !
    !Description:
    !   The Hamiltonian is read from file wannier90_hr.dat
    !   lattice vectors are read from file POSCAR
    !   The formula used is Phys. Rev. B 91, 134402 (2015), Eq. 4
    !
    !Args:
    !   nk(integer(3)): number of k points
    !   gam: the value of Gamma 
    !   Ef: the Fermi level
    !--------------------------------------------------------------------------
    real(dp) :: she_inter_para(3,3,3)
    integer, intent(in) :: nk(3)
    real(dp), intent(in) :: gam
    real(dp), intent(in) :: Ef
    integer, intent(in) :: rank

    integer :: n_wann
    integer :: n_r
    integer, allocatable :: r_deg(:)
    integer, allocatable :: rpts(:,:)
    complex(dp), allocatable :: Hr(:,:,:)
    real(dp) :: latt_vecs(3,3)

    call read_Hr(n_wann,n_r,r_deg,rpts,Hr)

    call read_structure(latt_vecs)

    she_inter_para = 0

    she_inter_para = reshape(integrate_sum_1uc_para(func,27,nk,latt_vecs,rank),[3,3,3])
    she_inter_para = she_inter_para / (2*pi)**3

    contains

        function func(k,n)
            real(dp), intent(in) :: k(3)
            integer, intent(in) :: n
            real(dp) :: func(n)

            real(dp) :: Xo(3,3,3)
            
            call she_inter_k(k,r_deg,rpts,Hr,gam,Ef,Xo)
            func = reshape(Xo,[27])

        end function

end function

end module

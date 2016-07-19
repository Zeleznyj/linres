module eval
use constants
use read, only: read_Hr, read_structure
use eval_k, only: cisp_inter_k
use k_integrate, only: integrate_sum_1uc

implicit none
private
public cisp_inter

contains

function cisp_inter(ind2,ind1)
    !--------------------------------------------------------------------------
    !This evaluates the interband CISP using a Wannier Hamiltonian.
    !--------------------------------------------------------------------------

    real(dp) :: cisp_inter(3,3)
    integer, optional :: ind1,ind2

    character(len=100) :: Hr_file
    integer :: n_wann
    integer :: n_r
    integer, allocatable :: r_deg(:)
    integer, allocatable :: rpts(:,:)
    complex(dp), allocatable :: Hr(:,:,:)
    real(dp) :: gam
    real(dp) :: Ef
    real(dp) :: latt_vecs(3,3)
    integer :: nk(3)
    real(dp) :: res(1)

    Hr_file="wannier90_hr.dat"

    call read_Hr(Hr_file,n_wann,n_r,r_deg,rpts,Hr)

    call read_structure(latt_vecs)

    nk = [10,10,10]

    gam = 0.01_dp
    Ef = 11_dp

    cisp_inter(:,:) = 0._dp

    if (present(ind1) .and. present(ind2)) then

        res = integrate_sum_1uc(func12,1,nk,latt_vecs)
        cisp_inter(ind1,ind2) = res(1)

    else

        cisp_inter = reshape(integrate_sum_1uc(func,9,nk,latt_vecs),[3,3])

    endif

    contains 

        function func(k,n)
            real(dp) :: k(3)
            integer :: n
            real(dp) :: func(n)

            real(dp) :: Xo(3,3)

            call cisp_inter_k(k,r_deg,rpts,Hr,gam,Ef,Xo)
            func = reshape(Xo,[9])

        end function

        function func12(k,n)
            real(dp) :: k(3)
            integer :: n
            real(dp) :: func12(n)

            real(dp) :: Xo(3,3)

            call cisp_inter_k(k,r_deg,rpts,Hr,gam,Ef,Xo,ind2,ind1)
            func12 = Xo(ind1,ind2)

        end function

end function

end module

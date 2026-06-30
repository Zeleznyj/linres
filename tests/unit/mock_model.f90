module mock_model_mod
!--------------------------------------------------------------------------
!Minimal 2-band gen_model fixture for unit tests (no JSON / file I/O, unlike
!the real wann/fplo models). Velocity, spin and orbital operators are the Pauli
!matrices; H(k) is a generic k-dependent 2x2 Hermitian so eigenvectors are
!non-trivial. Chosen so that operator-construction results are analytic:
!  1/2 {sigma_i, sigma_j} = delta_ij * I.
!--------------------------------------------------------------------------
use generic_model, only: gen_model
use input, only: projs_type
implicit none
private
integer, parameter :: dp = kind(0.0d0)
public :: mock_model

type, extends(gen_model) :: mock_model
contains
    procedure :: init        => mock_init
    procedure :: create_Hk   => mock_create_Hk
    procedure :: create_vk   => mock_create_vk
    procedure :: create_smat => mock_create_smat
    procedure :: create_lmat => mock_create_lmat
    procedure :: create_vk_dk => mock_create_vk_dk
    procedure :: def_projs   => mock_def_projs
end type

contains

function pauli() result(s)
    !s(:,:,1)=sigma_x, s(:,:,2)=sigma_y, s(:,:,3)=sigma_z
    complex(dp) :: s(2,2,3)
    complex(dp), parameter :: ii = (0.0_dp,1.0_dp)
    s = (0.0_dp,0.0_dp)
    s(1,2,1) = (1.0_dp,0.0_dp); s(2,1,1) = (1.0_dp,0.0_dp)
    s(1,2,2) = -ii;             s(2,1,2) = ii
    s(1,1,3) = (1.0_dp,0.0_dp); s(2,2,3) = (-1.0_dp,0.0_dp)
end function

subroutine mock_init(self)
    class(mock_model) :: self
    self%n_orb = 2
    self%f_type = 1
end subroutine

subroutine mock_create_Hk(self, k, Hk)
    class(mock_model) :: self
    real(dp), intent(in) :: k(3)
    complex(dp), allocatable, intent(out) :: Hk(:,:)
    complex(dp) :: s(2,2,3)
    s = pauli()
    allocate(Hk(2,2))
    !generic k-dependent Hermitian: k.sigma
    Hk = k(1)*s(:,:,1) + k(2)*s(:,:,2) + k(3)*s(:,:,3)
end subroutine

subroutine mock_create_vk(self, k, vk, ind)
    class(mock_model) :: self
    real(dp), intent(in) :: k(3)
    complex(dp), allocatable, intent(out) :: vk(:,:,:)
    integer, intent(in), optional :: ind
    allocate(vk(2,2,3))
    vk = pauli()
end subroutine

subroutine mock_create_smat(self, k, smat, atom)
    class(mock_model) :: self
    real(dp), intent(in) :: k(3)
    complex(dp), allocatable, intent(out) :: smat(:,:,:)
    integer, optional, intent(in) :: atom
    allocate(smat(2,2,3))
    smat = pauli()          ! projection-independent in the mock
end subroutine

subroutine mock_create_lmat(self, k, lmat, atom)
    class(mock_model) :: self
    real(dp), intent(in) :: k(3)
    complex(dp), allocatable, intent(out) :: lmat(:,:,:)
    integer, optional, intent(in) :: atom
    allocate(lmat(2,2,3))
    lmat = pauli()
end subroutine

subroutine mock_create_vk_dk(self, k, vk_dk)
    class(mock_model) :: self
    real(dp), intent(in) :: k(3)
    complex(dp), allocatable, intent(out) :: vk_dk(:,:,:,:)
    allocate(vk_dk(2,2,3,3))
    vk_dk = (0.0_dp,0.0_dp)
end subroutine

subroutine mock_def_projs(self, projs)
    class(mock_model) :: self
    type(projs_type), intent(in) :: projs
    ! no-op: the mock spin operator does not depend on projections
end subroutine

end module

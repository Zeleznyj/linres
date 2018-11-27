module funcs

use constants
use input, only: projs_type
use blas95

implicit none

contains

subroutine rotate_spin_matrix(smat,s_rot_axis,s_rot_angle,projs,atom)
    !--------------------------------------------------------------------------
    !Rotates the spin matrices.
    !
    !The spin rotation matrix is given by:
    !   cos(phi/2)*I-i*sin(phi/2)* dot(sigma,n)
    !where phi is the rotation angle,n is is the rotation axis, I is the identity
    !matrix and sigma is vector of pauli matrices. In our case sigma are the spin
    ! matrices.
    !Args:
    !   smat: the spin matrices. This is overwritten on output
    !   s_rot_axis: the rotation axis
    !   s_rot_angle: the rotation angle
    !   projs: defines projections on atoms
    !   atom: atom on which the projection is done
    !Returns:
    !   smat: the rotated spin matrix
    !--------------------------------------------------------------------------
    complex(dp), intent(inout) :: smat(:,:,:)
    real(dp), intent(in) :: s_rot_axis(3)
    real(dp), intent(in) :: s_rot_angle
    type(projs_type), optional, intent(in) :: projs
    integer, optional, intent(in) :: atom

    integer :: n_wann,i,orb
    complex(dp), allocatable  :: smat_t(:,:,:),srot(:,:), I_mat(:,:)

    if (.not. (present(projs) .eqv. present(atom))) then
        stop 'either both projs and atom must be present or none of them must be present'
    endif

    n_wann = size(smat,1)

    allocate(srot(n_wann,n_wann))
    allocate(smat_t(n_wann,n_wann,3))
    allocate(I_mat(n_wann,n_wann))

    I_mat = 0._dp
    if (.not. present(projs)) then
        do i=1,n_wann
            I_mat(i,i) = (1._dp,0._dp)
        end do
    else
        do i =1,projs%n_orbs(atom)
            orb = projs%orbs(i,atom)
            I_mat(orb,orb) = (1._dp,0._dp)
        end do
    end if

    srot = cos(s_rot_angle/2) * I_mat - (0_dp,1_dp) * sin(s_rot_angle/2) * ( smat(:,:,1) * s_rot_axis(1) + &
        smat(:,:,2) * s_rot_axis(2) + smat(:,:,3) * s_rot_axis(3) )

    do i=1,3
        call gemm(smat(:,:,i),srot,smat_t(:,:,i),transb='C')
        call gemm(srot,smat_t(:,:,i),smat(:,:,i))
    end do
end subroutine

end module

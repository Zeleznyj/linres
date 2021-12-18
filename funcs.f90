module funcs

use constants
use input, only: input_type,projs_type
use blas95

implicit none

contains

function test_projs(projs) result(ok)
    !--------------------------------------------------------------------------
    !Tests if projs contain both spin-up and spin-down orbitals, which is
    !necessary in the FPLO mode. In the wannier mode, this seems to not be necessary
    !at this point, though rotations would probablly not work.
    !
    !Assumes the s_type = 1 type of spin matrix.
    !--------------------------------------------------------------------------

    type(projs_type), intent(in) :: projs
    logical :: ok

    integer :: a,i,orb

    ok = .true.
    do a =1,projs%n_atoms
        do i=1,projs%n_orbs(a)
            orb = projs%orbs(i,a)
            if (modulo(orb,2) == 1) then
                if (i == projs%n_orbs(a)) then
                    ok = .false.
                else
                    if (projs%orbs(i+1,a) /= orb+1) then
                        ok = .false.
                    endif
                endif
            endif
        enddo
    enddo
    
end function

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

function factorial(n) result(f)
!--------------------------------------------------------------------------
!Returns the factorial of n.
!--------------------------------------------------------------------------
    integer, intent(in) :: n
    real(dp) :: f
    integer :: i
    f = 1.0_dp
    do i=1,n
        f = f * i
    end do
end function

function WignerD(l, m1, m2, beta) result (d)
    real(dp) :: d
    integer, intent(in) :: l, m1, m2
    real(dp), intent(in) :: beta
    real(dp) :: factor
    real(dp) :: sum, numerator, denominator
    real(dp) :: sinb, cosb
    integer :: nu, maxnu, minnu

    factor = sqrt(factorial(l+m1)*factorial(l-m1) &
         & *factorial(l+m2)*factorial(l-m2))

    sinb = sin(beta/2)
    cosb = cos(beta/2)

    sum = 0.0_dp
    minnu = max(0, -m1+m2)
    maxnu = min(l-m1, l+m2)
    do nu=minnu, maxnu, 1
       numerator = cosb**(2*l-m1+m2-2*nu) * sinb**(2*nu+m1-m2)
       denominator = factorial(l-m1-nu) * factorial(l+m2-nu) &
            & * factorial(nu) * factorial(nu+m1-m2)
       sum = sum + (-1)**(nu-m1+m2) * numerator / denominator
    end do

    d = factor * sum
end function WignerD

subroutine rotate_orbital_matrix(lmat,l_theta,l_phi,lnums,projs,atom)
    !--------------------------------------------------------------------------
    !Rotates the orbital angular momentum matrices with Euler angles theta and phi (gamma=0).
    !(Ref. A.R. Edmonds, "Angular Momentum in Quantum Mechanics: Revised Ed.", Chapter 4, 1968)
    !
    ! matrices.
    !Args:
    !   smat: the spin matrices. This is overwritten on output
    !   l_theta: the polar rotation angle
    !   l_phi: the azimuthal rotation angle
    !   lnums: the list of orbital angular momentum numbers
    !   projs: defines projections on atoms (Unimplemented)
    !   atom: atom on which the projection is done (Unimplemented)
    !Returns:
    !   smat: the rotated spin matrix
    !--------------------------------------------------------------------------
    complex(dp), intent(inout) :: lmat(:,:,:)
    real(dp), intent(in) :: l_theta,l_phi
    integer, intent(in) :: lnums(:)
    type(projs_type), optional, intent(in) :: projs
    integer, optional, intent(in) :: atom

    integer :: n_wann,i,orb
    integer :: l, il, m1, lm1, m2, lm2,iwan,n_lblock,ilb,lsize,idim
    integer, allocatable :: lblock_begin(:)
    real(dp) :: small_d
    complex(dp) :: val, img=(0._dp,1._dp)
    complex(dp), allocatable  :: I_mat(:,:), rot_l(:,:), full_rot_l(:,:)

    ! write(*,*) 'Start rotation of orbital angular momentum matrices'
    ! write(*,*) 'theta', l_theta, 'phi', l_phi
    n_wann = size(lmat,1)
    ! write(*,*) 'n_wann',n_wann
    n_lblock=0
    i=1
    do
        n_lblock=n_lblock+1
        i=i+2*(2*lnums(i)+1)
        if (i > n_wann) exit
    end do
    ! write(*,*) 'n_lblock',n_lblock
    allocate(lblock_begin(n_lblock))
    lblock_begin(1)=1
    do i=2,n_lblock
        lblock_begin(i)=lblock_begin(i-1)+(2*lnums(lblock_begin(i-1)*2)+1)
    end do
    ! write(*,*) 'lblock_begin',lblock_begin

    if (abs(l_theta)>1.0d-12) then
        allocate(full_rot_l(n_wann,n_wann))
        full_rot_l = 0._dp
        do ilb=1, n_lblock
            iwan=lblock_begin(ilb)*2-1
            ! Generate rotation matrix of L-subspace
            if (allocated(rot_l)) deallocate(rot_l)
            lsize=2*lnums(iwan)+1
            ! write(*,*) 'iwan',iwan, 'l',lnums(iwan), 'lsize',lsize
            allocate(rot_l(lsize,lsize))
            rot_l=(0._dp,0._dp)

            l = lnums(iwan)
            do m1=-l, l, 1
                lm1 = l+m1+1
                do m2=-l, l, 1
                    lm2 = l+m2+1
    
                    small_d = WignerD(l, m1, m2, l_theta)
                    val = exp(-img*l_phi*m1) * small_d
                    rot_l(lm1, lm2)=val
                end do
            end do
            full_rot_l(iwan:iwan+2*lsize-1:2,iwan:iwan+2*lsize-1:2) = rot_l
            full_rot_l(iwan+1:iwan+2*lsize:2,iwan+1:iwan+2*lsize:2) = rot_l
            ! write(*,*) 'rot_l=',lnums(iwan),rot_l
            ! write(*,*) iwan+1,iwan+2*lsize
            ! write(*,*)lmat(iwan+1:iwan+2*lsize:2,iwan+1:iwan+2*lsize:2,3)
            ! do idim=1,3
            !     lmat(iwan:iwan+2*lsize-1:2,iwan:iwan+2*lsize-1:2,idim)=matmul(lmat(iwan:iwan+2*lsize-1:2,iwan:iwan+2*lsize-1:2,idim),rot_l)
            !     lmat(iwan+1:iwan+2*lsize:2,iwan+1:iwan+2*lsize:2,idim)=matmul(lmat(iwan+1:iwan+2*lsize:2,iwan+1:iwan+2*lsize:2,idim),rot_l)
            ! end do
        end do
        do idim=1,3
            lmat(:,:,idim)=matmul(lmat(:,:,idim),full_rot_l)
        end do
        ! write(*,*) lmat(26:30:2,26:30:2)
    end if
    ! stop 'DEBUG'
end subroutine

function Fermi_Dirac_d1(E,Ef,T,tres) result(f)
    !--------------------------------------------------------------------------
    !First derivative of the Fermi-Dirac distribution function
    !--------------------------------------------------------------------------
    real(dp), intent(in) :: E
    real(dp), intent(in) :: Ef
    real(dp), intent(in) :: T
    integer, intent(in), optional :: tres
    real(dp) :: f

    integer :: tres_in
    real(dp) :: kT

    if (not(present(tres))) then
        tres_in = 50
    else
        tres_in = tres
    endif
    kT = kB * T
    if ( abs( (E - Ef) / kT ) > tres_in ) then
        f = 0._dp
    else
        f = -1 / kT / (1 + exp( (E - Ef) / kT ))**(2) * exp( (E - Ef) / kT )
    endif

end function

function Fermi_Dirac_d2(E,Ef,T,tres) result(f)
    !--------------------------------------------------------------------------
    !Second derivative of the Fermi-Dirac distribution function
    !--------------------------------------------------------------------------
    real(dp), intent(in) :: E
    real(dp), intent(in) :: Ef
    real(dp), intent(in) :: T
    integer, intent(in), optional :: tres
    real(dp) :: f

    integer :: tres_in
    real(dp) :: kT

    if (not(present(tres))) then
        tres_in = 50
    else
        tres_in = tres
    endif
    kT = kB * T
    if ( abs( (E - Ef) / kT ) > tres_in ) then
        f = 0._dp
    else
        f = 1 / kT**2 *  2 * ( 1 + exp( (E - Ef) / kT ) )**(-3) * exp(  2*(E - Ef) / kT) - &
            1 / kT**2 * ( 1 + exp( (E - Ef) / kT ) )**(-2) * exp(  (E - Ef) / kT) 
    endif

end function


end module

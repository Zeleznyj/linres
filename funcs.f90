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
    ! Rotates the orbital angular momentum matrices with Euler angles theta and phi (gamma=0).
    ! L'=D^-1*L*D where D is the rotation matrix of sperical harmonics.
    !(See A.R. Edmonds, "Angular Momentum in Quantum Mechanics: Revised Ed.", Chapter 4, 1968)
    ! Since we rotate the full space, this routine is applicable to a non-local orbital matrix.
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

    integer :: n_wann,i
    integer :: l,  m1, lm1, m2, lm2,iwan,n_lblock,il,lsize
    integer, allocatable :: lblock_begin(:)
    real(dp) :: small_d
    complex(dp) :: val, img=(0._dp,1._dp)
    complex(dp), allocatable  :: rot_lsub(:,:), rot_l(:,:), temp_l(:,:)

    ! If theta is zero, we don't need to rotate the matrix
    if (abs(l_theta) < 1.0d-12) return
    
    n_wann = size(lmat,1)
    !>>>>>>>> Delimit the orbital subspace >>>>>>>>>
    n_lblock=0
    i=1
    do
        n_lblock=n_lblock+1
        i=i+2*(2*lnums(i)+1)
        if (i > n_wann) exit
    end do
    
    allocate(lblock_begin(n_lblock))
    lblock_begin(1)=1
    do i=2,n_lblock
        lblock_begin(i)=lblock_begin(i-1)+(2*lnums(lblock_begin(i-1)*2)+1)
    end do
    !<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

    allocate(temp_l(n_wann,n_wann),rot_l(n_wann,n_wann))
    rot_l = 0._dp
    do il=1, n_lblock
        iwan=lblock_begin(il)*2-1
        ! Generate rotation matrix of L-subspace
        if (allocated(rot_lsub)) deallocate(rot_lsub)
        lsize=2*lnums(iwan)+1
        allocate(rot_lsub(lsize,lsize))
        rot_lsub=(0._dp,0._dp)

        l = lnums(iwan)
        do m1=-l, l, 1
            lm1 = l+m1+1
            do m2=-l, l, 1
                lm2 = l+m2+1

                small_d = WignerD(l, m2, m1, l_theta)
                val = exp(img*l_phi*m1) * small_d
                rot_lsub(lm1, lm2)=val
            end do
        end do
        rot_l(iwan:iwan+2*lsize-1:2,iwan:iwan+2*lsize-1:2) = rot_lsub
        rot_l(iwan+1:iwan+2*lsize:2,iwan+1:iwan+2*lsize:2) = rot_lsub
    end do
    do i=1,3
        call gemm(lmat(:,:,i),rot_l,temp_l)
        call gemm(rot_l,temp_l,lmat(:,:,i),transa='C')
    end do
    ! stop 'DEBUG'
end subroutine

subroutine convert_spherical_to_cubic(lmat,lnums,inverse)
    !--------------------------------------------------------------------------
    ! Converts the orbital matrices from spherical to cubic basis in FPLO order.
    !--------------------------------------------------------------------------
    complex(dp), intent(inout) :: lmat(:,:,:)
    integer, intent(in) :: lnums(:)
    integer :: n_wann,i
    integer :: l,iwan,n_lblock,il,lsize
    integer :: m_abs, im, ip, im1, im2
    integer, allocatable :: lblock_begin(:)
    complex(dp) :: img=(0._dp,1._dp)
    complex(dp), allocatable  :: cnv_lsub(:,:), cnv_l(:,:), temp_l(:,:)
    real(dp) :: rt1_2=sqrt(0.5_dp), sgn
    logical, intent(in), optional :: inverse
    n_wann = size(lmat,1)

    !>>>>>>>> Delimit the orbital subspace >>>>>>>>>
    n_lblock=0
    i=1
    do
        n_lblock=n_lblock+1
        i=i+2*(2*lnums(i)+1)
        if (i > n_wann) exit
    end do
    allocate(lblock_begin(n_lblock))
    lblock_begin(1)=1
    do i=2,n_lblock
        lblock_begin(i)=lblock_begin(i-1)+(2*lnums(lblock_begin(i-1)*2)+1)
    end do
    !<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

    !>>>>>>>> Create the conversion matrix U >>>>>>>>>
    allocate(temp_l(n_wann,n_wann),cnv_l(n_wann,n_wann))
    cnv_l = 0._dp
    do il=1, n_lblock
        iwan=lblock_begin(il)*2-1
        ! Generate conversion matrix of L-subspace
        if (allocated(cnv_lsub)) deallocate(cnv_lsub)
        l = lnums(iwan)
        lsize=2*l+1
        allocate(cnv_lsub(lsize,lsize))
        cnv_lsub=(0._dp,0._dp)


        cnv_lsub(l+1,l+1)=1._dp
        do m_abs=1,l
            ! m<0
            im=l+1-m_abs
            ip=l+1-m_abs
            cnv_lsub(im,ip)=img*rt1_2
            ip=l+1+m_abs
            cnv_lsub(im,ip)=rt1_2
            ! m>0
            sgn=1._dp-2._dp*mod(m_abs,2)
            im=l+1+m_abs
            ip=l+1-m_abs
            cnv_lsub(im,ip)=-sgn*img*rt1_2
            ip=l+1+m_abs
            cnv_lsub(im,ip)=sgn*rt1_2
        end do
        ! cnv_lsub(l+1,l+1)=1._dp
        ! do im1=1,l
        !     im2=2*l+1-im1+1
        !     sgn=(1._dp-2._dp*mod(l+1-im1,2))
        !     ! im1 denote the index of |l,-m>
        !     ! im2 denote the index of |l,m>
        !     cnv_lsub(im1,im1)=-img*rt1_2 ! sign is wrong
        !     cnv_lsub(im1,im2)=rt1_2
        !     cnv_lsub(im2,im1)=sgn*img*rt1_2 sign is wrong
        !     cnv_lsub(im2,im2)=sgn*rt1_2
        ! end do
        cnv_l(iwan:iwan+2*lsize-1:2,iwan:iwan+2*lsize-1:2) = cnv_lsub
        cnv_l(iwan+1:iwan+2*lsize:2,iwan+1:iwan+2*lsize:2) = cnv_lsub
    end do
    !<<<<<<<<<<<<<<<< Inverse transform <<<<<<<<<<<<<<<<<<<<<<<<<<
    if (present(inverse)) then
        if (inverse) then
            do i=1,3
                ! LU*
                call gemm(lmat(:,:,i),cnv_l,temp_l,transb='C')
                ! ULU*
                call gemm(cnv_l,temp_l,lmat(:,:,i))
            end do
            return
            stop 'End of Func' 
        end if
    end if
    ! >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
    do i=1,3
        ! LU
        call gemm(lmat(:,:,i),cnv_l,temp_l)
        ! U*LU
        call gemm(cnv_l,temp_l,lmat(:,:,i),transa='C')
    end do
end subroutine

subroutine rotate_matrix_vector(mat,theta,phi)
    !--------------------------------------------------------------------------
    ! Rotates a vector of matrices like (Lx,Ly,Lz) with Euler angles theta and phi (gamma=0).
    ! 
    !
    !Args:
    !   mat: the spin matrices. This is overwritten on output
    !   theta: the polar rotation angle
    !   phi: the azimuthal rotation angle
    !   !Returns:
    !   mat: the rotated spin matrix
    !--------------------------------------------------------------------------
    complex(dp), intent(inout) :: mat(:,:,:)
    real(dp), intent(in) :: theta,phi

    integer :: n_wann,i
    complex(dp), allocatable  :: rot_mat(:,:,:)
    real(dp) :: sint,cost,sinp,cosp
    
    sint = sin(theta)
    cost = cos(theta)
    sinp = sin(phi)
    cosp = cos(phi)

    n_wann = size(mat,1)
    allocate(rot_mat(n_wann,n_wann,3))
    rot_mat(:,:,1)=cost*cosp*mat(:,:,1)-sinp*mat(:,:,2)+sint*cosp*mat(:,:,3)
    rot_mat(:,:,2)=cost*sinp*mat(:,:,1)+cosp*mat(:,:,2)+sint*sinp*mat(:,:,3)
    rot_mat(:,:,3)=-sint*mat(:,:,1)+cost*mat(:,:,3)
    mat(:,:,:)=rot_mat(:,:,:)
end subroutine

subroutine rotate_band_tensor(curv,xaxis,yaxis,zaxis)
    !--------------------------------------------------------------------------
    ! Rotates a per-band rank-2 tensor curv(n,3,3) to a new coordinate system:
    ! curv_n -> R curv_n R^T, where the rows of R are xaxis, yaxis, zaxis. This is
    ! the same axis convention as rotate_matrix_vector_axis applied to both
    ! Cartesian indices.
    !
    !Args:
    !   curv: the tensor, shape (n,3,3). This is overwritten on output
    !   xaxis: the x-axis of the new coordinate system
    !   yaxis: the y-axis of the new coordinate system
    !   zaxis: the z-axis of the new coordinate system
    !Returns:
    !   curv: the rotated tensor
    !--------------------------------------------------------------------------
    real(dp), intent(inout) :: curv(:,:,:)
    real(dp), intent(in) :: xaxis(3),yaxis(3),zaxis(3)

    real(dp) :: rot(3,3)
    integer :: n

    rot(1,:) = xaxis
    rot(2,:) = yaxis
    rot(3,:) = zaxis
    do n=1,size(curv,1)
        curv(n,:,:) = matmul(rot,matmul(curv(n,:,:),transpose(rot)))
    end do
end subroutine

subroutine rotate_matrix_vector_axis(mat,xaxis,yaxis,zaxis)
    !--------------------------------------------------------------------------
    ! Rotates a vector of matrices like (vx,vy,vz) with new coordinate system.
    ! 
    !
    !Args:
    !   mat: the spin matrices. This is overwritten on output
    !   xaxis: the x-axis of the new coordinate system
    !   yaxis: the y-axis of the new coordinate system
    !   zaxis: the z-axis of the new coordinate system
    !   !Returns:
    !   mat: the rotated spin matrix
    !--------------------------------------------------------------------------
    complex(dp), intent(inout) :: mat(:,:,:)
    real(dp), intent(in) :: xaxis(3),yaxis(3),zaxis(3)

    integer :: n_wann,i
    complex(dp), allocatable  :: rot_mat(:,:,:)
    real(dp) :: xi,xj,xk,yi,yj,yk,zi,zj,zk

    n_wann = size(mat,1)
    allocate(rot_mat(n_wann,n_wann,3))
    rot_mat(:,:,1)=xaxis(1)*mat(:,:,1)+xaxis(2)*mat(:,:,2)+xaxis(3)*mat(:,:,3)
    rot_mat(:,:,2)=yaxis(1)*mat(:,:,1)+yaxis(2)*mat(:,:,2)+yaxis(3)*mat(:,:,3)
    rot_mat(:,:,3)=zaxis(1)*mat(:,:,1)+zaxis(2)*mat(:,:,2)+zaxis(3)*mat(:,:,3)
    mat(:,:,:)=rot_mat(:,:,:)
end subroutine

! subroutine get_local_lmat(l, lmat)
!     !--------------------------------------------------------------------------
!     ! Returns the local orbital angular momentum matrices.
!     !--------------------------------------------------------------------------
!     integer, intent(in) :: l
!     complex(dp), intent(out), allocatable :: lmat(:,:,:)
!     integer :: im, m, tmp
!     complex(dp) :: img=(0._dp,1._dp)

!     if (.not. allocated(lmat)) allocate(lmat(2*l+1,2*l+1,3))    
!     lmat(:,:,:)=0._dp
!     do im=1,2*l+1
!         m=im-1-l
!         lmat(im,im,3)=m
!         if (im > 1) then
!             tmp=0.5_dp*sqrt(real(l*(l+1)-m*(m-1)))
!             lmat(im,im-1,1)=tmp ! J-/2
!             lmat(im,im-1,2)=img*tmp ! -J-/2i=iJm/2
!         end if
!         if (im < 2*l+1) then
!             tmp=0.5_dp*sqrt(real(l*(l+1)-m*(m+1)))
!             lmat(im,im+1,1)=tmp ! J+/2
!             lmat(im,im+1,2)=-img*tmp ! J+/2i=iJm/2
!         end if
!     end do
! end subroutine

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

    if (.not. present(tres)) then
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

    if (.not. present(tres)) then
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

subroutine check_angl_mom_algebra(ammat,dim)
    complex(dp), intent(in) :: ammat(:,:,:)
    integer, intent(in) :: dim
    integer :: i,j,s
    complex(dp), allocatable :: tmp1(:,:),tmp2(:,:),tmp3(:,:)
    complex(dp) :: sum
    allocate(tmp1(dim,dim))
    allocate(tmp2(dim,dim))
    allocate(tmp3(dim,dim))

    ! write(*,*) "Diagonal matrix"
    ! do i=1,3
    !     write(*,*) '>>>>> matrix = ',i
    !     do j=1,dim
    !         write(*,*) ammat(j,j,i)
    !     end do
    ! end do
    ! write(*,*)"Trace:"
    ! do i=1,3
    !     sum = 0._dp
    !     do j=1,dim
    !         sum = sum + ammat(j,j,i)
    !     end do
    !     write(*,*) sum
    ! end do
    ! write(*,*) "Hermiticity"
    ! do i=1,3
    !     do j=1,dim
    !         write(*,*) ammat(5,j,i)-dconjg(ammat(j,5,i))
    !     end do
    ! end do
    write(*,*) "(LxLy-LyLx)-iLz"
    call gemm(ammat(:,:,1),ammat(:,:,2),tmp1)
    call gemm(ammat(:,:,2),ammat(:,:,1),tmp2)
    tmp3=-ii*(tmp1-tmp2)-ammat(:,:,3)
    write(*,*) maxval(abs(tmp3(:,:)))
    ! write(*,*) maxval(abs(ammat(:,:,3)))

    write(*,*) "(LyLz-LzLy)-iLx"
    call gemm(ammat(:,:,2),ammat(:,:,3),tmp1)
    call gemm(ammat(:,:,3),ammat(:,:,2),tmp2)
    tmp3=-ii*(tmp1-tmp2)-ammat(:,:,1)
    write(*,*) maxval(abs(tmp3(:,:))) 
    ! write(*,*) maxval(abs(ammat(:,:,1)))

    write(*,*) "(LzLx-LxLz)-iLy"
    call gemm(ammat(:,:,3),ammat(:,:,1),tmp1)
    call gemm(ammat(:,:,1),ammat(:,:,3),tmp2)
    tmp3=-ii*(tmp1-tmp2)-ammat(:,:,2)
    write(*,*) maxval(abs(tmp3(:,:)))
    ! write(*,*) maxval(abs(ammat(:,:,2)))

    ! write(*,*) "Diagonal matrix Lx"
    ! do i=1,dim,2
    !     write(*,*) '(',i,',',i,') = ', ammat(i,i,1)
    ! end do
    ! write(*,*) "Diagonal matrix Ly"
    ! do i=1,dim,2
    !     write(*,*) '(',i,',',i,') = ', ammat(i,i,2)
    ! end do
    ! write(*,*) "Diagonal matrix Lz"
    ! do i=1,dim,2
    !     write(*,*) '(',i,',',i,') = ', ammat(i,i,3)
    ! end do    
    ! ! write(*,*)"Print large elems"
    ! do i=1,3
    !     write(*,*) '>>>>> matrix = ',mod(i+1,3)+1, 'dim=', dim
    !     call gemm(ammat(:,:,i),ammat(:,:,mod(i,3)+1),tmp1)
    !     call gemm(ammat(:,:,mod(i,3)+1),ammat(:,:,i),tmp2)
    !     tmp3=ii*(tmp1-tmp2)+ammat(:,:,mod(i+1,3)+1)
    !     do j=1,dim
    !         do s=1,dim
    !             if (abs(tmp3(j,s)) > 1) write(*,*) '(',j,',',s,') = ',tmp3(j,s)
    !         end do
    !     end do
    ! end do
end subroutine

end module

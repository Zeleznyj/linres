module fplo_model_mod
!--------------------------------------------------------------------------
!This module reads a Wannier Hamiltonian produced by the FPLO DFT code.
!--------------------------------------------------------------------------
use mpi
use generic_model
use constants
use input
use blas95
use json_module
use funcs, only: test_projs,rotate_spin_matrix,rotate_orbital_matrix,convert_sperical_to_cubic,Check_OAM_Argebra

implicit none
type, extends (gen_model) :: fplo_model

    integer :: n_Hrs
    integer :: n_wann
    integer :: num_orb
    integer :: nspin
    integer :: half
    integer, allocatable :: half_leno(:)
    real(dp), allocatable :: rhos(:,:)
    integer, allocatable :: orbs(:,:)
    complex(dp), allocatable :: Hr(:)
    complex(dp), allocatable :: H_rhos(:,:)
    complex(dp), allocatable :: exp_tot(:)
    real(dp) :: exp_tot_k(3)
    integer, allocatable :: len_orb(:)
    type(projs_type) :: projs
    logical :: projs_defined
    real(dp) :: q_axis(3)
    real(dp) :: latt_vecs(3,3)
    integer, allocatable :: main_quants(:),azimuth_quants(:), mag_quants(:),spin_quants(:)
    
    contains
        procedure :: init
        procedure :: create_smat
        procedure :: create_Hk
        procedure :: create_vk
        procedure :: def_projs
        procedure :: create_vk_dk
        procedure :: fourrier_trans
        procedure :: get_latt_vecs => get_latt_vecs_fplo
        procedure :: create_lmat => create_lmat_fplo
        procedure :: create_fulllmat => create_fulllmat_fplo
end type

contains

subroutine init(self)
    !--------------------------------------------------------------------------
    !Reads the hamiltonian matrix elements in the tight-binding basis outputted by
    !sd_model.py.
    !
    !Returns (module variables):
    !   n_orb (integer): number of basis functions
    !   n_Hrs (integer): number of Hamiltonian matrix elements
    !   rhos (real(3,n_orb)): rhos that appear in the exponential for each matrix element
    !       rho is given in fractional coordinates and is defined as:
    !   orbs (integer(3,n_orb): the orbitals of each matrix element
    !   Hr (complex(:)): the Hamiltonian matrix elements stored as:
    !       Hr(i) = < orbs(1,i)|Hr|orbs(2,i) >
    !--------------------------------------------------------------------------

    class(fplo_model) :: self
    
    integer :: j,a,i
    integer :: u,n,m,l
    real(dp) :: r(3)
    real(dp) :: val(2)
    real(dp) :: latt_vecs(3,3)
    integer :: startpoint 
    integer :: x
    integer :: l_orb
    character(256) :: detect
    character(256) :: detective
    type(json_file) :: json
    character(len=:), allocatable :: ham_filename
    logical :: found,found2
    real(dp) :: rot_angle_t
    real(dp), allocatable :: q_axis_t(:)
    integer :: current_spin
    character(256) :: line

    json = parse_input()
    call json%get('model.fplo.hamiltonian_file',ham_filename,found)
    if (.not. found) then
        stop 'model.fplo.hamiltonian_file must be present'
    endif

    call json%get('model.fplo.quantization_axis',q_axis_t,found)
    if (found) then
        if (size(q_axis_t) /= 3) then
            stop 'wrong model.fplo.s_rot_axis dimension'
        endif
        self%q_axis = q_axis_t/norm2(q_axis_t)
    endif

    if (.not. found) then
        write(*,*) 'quantization_axis not defined in the input file, setting to [0,0,1]'
        self%q_axis = [0,0,1]
    endif

    open(newunit=u, file=ham_filename, status='old')
    ! Read hamdata
    ! Lattice vectors
    do
        read(u,'(a)') detect
        if (detect=='lattice_vectors:') then
            do i=1, 3
                read(u,*) latt_vecs(:,i)
                self%latt_vecs(:,i)=latt_vecs(:,i)*bohr
            end do
            exit
        end if
    end do
    ! Num of Wannier basis
    do
        read(u,'(a)') detect
        if (detect=='nwan:') then    
            read(u,*) self%n_wann
            exit
        end if
    end do
    ! Num of spin
    do
        read(u,'(a)') detect
        if (detect=='nspin:') then
            read(u,*) self%nspin
            exit
        end if
    end do
    self%n_wann=self%nspin*self%n_wann

    ! Orbital quantization number
    allocate(self%main_quants(self%n_wann))
    allocate(self%azimuth_quants(self%n_wann))
    allocate(self%mag_quants(self%n_wann))
    allocate(self%spin_quants(self%n_wann))
    do
        read(u,'(a)') detect
        if (detect=='wannames:') then
            do i=1, self%n_wann/self%nspin
                read(u,'(a)') line
                ! write(*,*) line 
                ! Get orbital charactor from line, ex. Pt1 6s+0up
                j=index(line," ")+1
                read(line(j:j),*) n
                select case(line(j+1:j+1))
                    case('s')
                        l=0
                    case('p')
                        l=1
                    case('d')
                        l=2
                    case('f')
                        l=3
                    case default
                        stop 'wrong orbital charactor'
                end select
                read(line(j+2:j+3),*) m
                if (self%nspin==1) then
                    self%main_quants(i)=n
                    self%azimuth_quants(i)=l
                    self%mag_quants(i) = m
                    select case(line(j+4:j+4))
                        case('u')
                            self%spin_quants(i)=1
                        case('d')
                            self%spin_quants(i)=-1
                        case default
                            self%spin_quants(i)=0
                    end select
                else
                    self%main_quants(2*i-1)=n
                    self%main_quants(2*i)=n
                    self%azimuth_quants(2*i-1)=l
                    self%azimuth_quants(2*i)=l
                    self%mag_quants(2*i)=m
                    self%mag_quants(2*i-1)=m
                    self%spin_quants(2*i-1)=1
                    self%spin_quants(2*i)=-1
                end if
            end do
            exit
        end if
    end do

    ! do i=1, self%n_wann
    !     write (*,*) self%main_quants(i),self%azimuth_quants(i),self%mag_quants(i),self%spin_quants(i)
    ! end do

    ! num_orb: number of combinations of orbitals
    if (self%nspin == 1) then
        self%num_orb = self%n_wann**2
    else
        self%num_orb = self%n_wann**2 / 2
    endif

    allocate(self%len_orb(self%num_orb))
    self%len_orb(:)=0_dp
    self%n_orb = self%n_wann

    ! if (self%nspin == 1) then
    !     startpoint = 2 * self%n_wann + 22
    ! else
    !     startpoint = 2 * self%n_wann/2 + 22
    ! endif

    rewind u
    ! Find start point for Tij
    startpoint = 0
    do
        read(u,'(a)') detect
        if (detect == 'Tij, Hij:') then
            startpoint=startpoint
            exit
        endif
        startpoint=startpoint+1
    enddo

    rewind u
    do i=1, startpoint
        read(u,*)
    end do

! We calculate here the number of values for each orbital combination
    x = 0
    current_spin = 1
    do 
        read(u,*) detect
        if (detect == 'Tij') then
                x = x + 1
                l_orb = - 2
        endif
        if (detect == 'end') then
                self%len_orb(x) = l_orb
                l_orb = l_orb - 1
                if ((detect==detective) .and. (detective=='end')) then
                    if (self%nspin == 1) then
                        exit
                    else
                        if (current_spin == 1) then
                            current_spin = 2
                        else
                            exit
                        endif
                    endif
                endif
        endif
        detective = detect
        l_orb = l_orb + 1
    end do
    rewind u
    
    self%n_Hrs = 0
    startpoint = startpoint + 1
    do i=1, startpoint
        read(u,*)
    end do
    if (self%nspin == 1) then
        self%half = self%n_wann*(self%n_wann + 1)/2
    else
        self%half = (self%n_wann/2) * ((self%n_wann/2) + 1)
    endif
    allocate(self%orbs(2,self%half))
    allocate(self%half_leno(self%half))

! Just keep the upper part of the Hamiltonian and count number of values
    x = 1
    do i=1, self%num_orb
        read(u,*) n,m
        if (n<m) then
                do j=1, self%len_orb(i)
                    read(u,*)
                end do
        else
                l_orb=0
                do j=1, self%len_orb(i)
                    read(u,*) 
                    self%n_Hrs = self%n_Hrs + 1
                    l_orb = l_orb + 1
                end do
                self%half_leno(x) = l_orb
                x = x + 1
        endif
        read(u,*)
        read(u,*)
        if (self%nspin == 2) then
            if (i == self%num_orb / 2) then
                read(u,*)
                read(u,*)
                read(u,*)
            endif
        endif
    end do

    rewind u
    
    allocate(self%rhos(3,self%n_Hrs))
    allocate(self%Hr(self%n_Hrs))
    allocate(self%H_rhos(3,self%n_Hrs))
    self%rhos(:,:)=0_dp
    self%Hr(:)=0_dp
    self%H_rhos(:,:)=0_dp
    do i=1, startpoint
        read(u,*)
    end do

! Save the data for the upper part
    x = 0
    a = 0
    current_spin = 1
    do i=1, self%num_orb
        read(u,*) n,m
        if (n<m) then
            do j=1, self%len_orb(i)
                read(u,*)
            end do
        else  
            a = a + 1       
            if (self%nspin == 1) then
                self%orbs(1,a) = n
                self%orbs(2,a) = m
            else
                if (current_spin == 1) then
                    self%orbs(1,a) = 2*n-1
                    self%orbs(2,a) = 2*m-1
                else
                    self%orbs(1,a) = 2*n
                    self%orbs(2,a) = 2*m
                endif
            endif
            do j=1, self%len_orb(i)
                x = x + 1
                read(u,*) r(:), val(:)
                r(:)= r(:)*bohr
                self%rhos(:,x) = r(:)
                self%Hr(x) = dcmplx(val(1),val(2))
                self%H_rhos(:,x) = ii*r(:)*self%Hr(x)
            end do
        endif
        read(u,*)
        read(u,*)
        if (self%nspin == 2) then
            if (i == self%num_orb / 2) then 
                read(u,*)
                read(u,*)
                read(u,*)
                current_spin = 2
            endif
        endif
    end do

    !x = 26
    !write(*,*) self%orbs(1,x)
    !write(*,*) self%orbs(2,x)
    !write(*,*) self%half_leno(x)
    !a = 0
    !do i=1,26-1
    !    a = a + self%half_leno(i)
    !end do
    !write(*,*) self%rhos(:,a+1:a+self%half_leno(x))
    !write(*,*) self%Hr(a+1:a+self%half_leno(x))

    close(u)
end subroutine

subroutine fourrier_trans(self,k,R_vec,K_mat)
    class(fplo_model) :: self
    real(dp), intent(in) :: k(3)
    complex(dp), intent(in) :: R_vec(:)
    complex(dp), intent(out) :: K_mat(:,:)

    integer :: a,j,i,n,m
    logical :: calculate_exp
    real(dp) :: r(3)

    if (allocated(self%exp_tot)) then
        if (norm2(self%exp_tot_k - k) > norm2(self%exp_tot_k + k)*1e-13) then
            calculate_exp = .true.
        else
            calculate_exp = .false.
        endif
    else 
         allocate(self%exp_tot(self%n_Hrs))
         calculate_exp = .true.
    endif

    if (calculate_exp) then
        do i=1, self%n_Hrs
            r = self%rhos(:,i)
            self%exp_tot(i)= dconjg(exp(ii*dot_product(k,r)))
        end do
        self%exp_tot_k = k
    endif

    j = 0
    a = 1
    do i=1, self%half
        n = self%orbs(1,i)
        m = self%orbs(2,i)
        j = j + self%half_leno(i)
        K_mat(n,m) = dotc(self%exp_tot(a:j),R_vec(a:j))
        a = j + 1
    end do

end subroutine

subroutine create_Hk(self,k,Hk)
    !--------------------------------------------------------------------------
    !Creates the k-dependent Hamiltonian at point k by Fourrier transforming Hr
    !
    !Description:
    !   H_k(n,m) = sum_R exp(i*k*rho)H_R(n,m)
    !   rho = R + p_m - p_n,
    !   we consider that orbital n is in the first unit cell, R is then vector
    !   of the cell of orbital m
    !   p_n,p_m are coordinates of atoms on which orbitals n,m are defined in
    !   the first unit cell
    !
    !Args:
    !   k (real(3)): the k point
    !Returns:
    !   Hk: the lower diagonal part of Hk
    !--------------------------------------------------------------------------

    class(fplo_model) :: self
    real(dp), intent(in) :: k(3)
    complex(dp), allocatable, intent(out) :: Hk(:,:)

    integer :: i,n,m,j,a
    real(dp) :: r(3)


    allocate(Hk(self%n_wann,self%n_wann))
    Hk(:,:)=0_dp

    call self%fourrier_trans(k,self%Hr,Hk)
    
end subroutine

subroutine create_vk(self,k,vk,ind)
    !--------------------------------------------------------------------------
    !Creates the velocity operator at point k as a derivative of Hk
    !
    !Description:
    !   Very similar to how Hk is calculated
    !   v_k(n,m) = 1/hbar * \partial(Hk)\partial(k) = 
    !       = 1/hbar * sum_R exp(i*k*rho)H_R(n,m) * i * rho
    !   When ind is present only the ind component of the velocity operator
    !   is calculated otherwise all three components are calculated
    !
    !Args: (needs output from read_Hr)
    !   k: k point 
    !   ind (optional): when present, only this component of the v operator is 
    !       returned
    !
    !Returns:
    !   vk: the velocity operator at point k
    !--------------------------------------------------------------------------

    class(fplo_model) :: self
    real(dp), intent(in) :: k(3)
    complex(dp), allocatable, intent(out) :: vk(:,:,:)
    integer, intent(in), optional :: ind

    integer :: i,j,n,m,s,a
    real(dp) :: r(3)

    logical :: use_subroutine
    
    allocate(vk(self%n_wann,self%n_wann,3))
    vk(:,:,:) = 0_dp
   
    do j=1,3
        if (present(ind)) then
            if (ind /= j) cycle
        endif
        call self%fourrier_trans(k,self%H_rhos(j,:),vk(:,:,j))
        do m=2, self%n_wann
            do n=1, m-1
                vk(n,m,j) = dconjg(vk(m,n,j))
            end do
        end do
    end do
    vk = vk / hbar
end subroutine

subroutine create_smat(self,k,smat,atom)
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
    class(fplo_model) :: self
    real(dp), intent(in) :: k(3)
    complex(dp), allocatable, intent(out) :: smat(:,:,:)
    integer, optional, intent(in) :: atom

    type(projs_type) :: projs

    integer :: i,orb,n_wann,atom_index
    real(dp) :: eul_angle(2)
    real(dp) :: new_z(3),tmp(3)
    logical :: rotate

    if ((.not. present(atom)) .or. (atom == 0)) then
        atom_index = 0
    else
        atom_index = atom
    end if

    if (atom_index /= 0) then
        if (.not. self%projs_defined) then
            stop 'projs must be defined to use projections'
        end if
        projs = self%projs
    end if

    n_wann = self%n_orb

    allocate(smat(n_wann,n_wann,3))
    smat(:,:,:) = 0._dp
    
    if ( atom_index == 0 ) then
    
        do i =1,n_wann/2
            !sigma_x
            smat(2*i-1, 2*i, 1) = 1._dp
            smat(2*i, 2*i-1, 1) = 1._dp
            !sigma_y
            smat(2*i-1, 2*i, 2) = (0._dp,-1._dp)
            smat(2*i, 2*i-1, 2) = (0._dp,1._dp)
            !sigma_z
            smat(2*i-1,2*i-1,3) = 1._dp 
            smat(2*i,2*i,3) = -1._dp 
        end do

    else
        do i =1,projs%n_orbs(atom)
            orb = projs%orbs(i,atom)
            if ( modulo(orb,2) == 0 ) then
                smat(orb-1,orb,1) = 1._dp 
                smat(orb-1,orb,2) = (0._dp,-1._dp)
                smat(orb,orb,3) = -1._dp
            else
                smat(orb+1,orb,1) = 1._dp
                smat(orb+1,orb,2) = (0._dp,1._dp) 
                smat(orb,orb,3) = 1._dp
            end if
        end do
    endif

    rotate = .true.
    if (rotate) then
        !rotate the spin matrices
        !in FPLO the quantization axis is always rotated to 001
        !The way this is done is according to the source code of FPLO:
        !First: rotate along z axis by eul_angle(1)
        !Second: rotate along new y axis by eul_angle(2)
        !The euler angles are defined below
        eul_angle(2)=acos(min(max(-1.0_dp,self%q_axis(3)),1.0_dp))
        eul_angle(1)=atan2(self%q_axis(2),self%q_axis(1))
        new_z = [ -sin(eul_angle(2)), 0.0_dp, cos(eul_angle(2)) ]
        if (atom_index == 0) then
            tmp=[0.0_dp,1.0_dp,0.0_dp]
            call rotate_spin_matrix(smat,tmp,-eul_angle(2))
            tmp=[0.0_dp,0.0_dp,1.0_dp]
            call rotate_spin_matrix(smat,tmp,-eul_angle(1))
        else
            tmp=[0.0_dp,1.0_dp,0.0_dp]
            call rotate_spin_matrix(smat,tmp,-eul_angle(2),self%projs,atom_index)
            tmp=[0.0_dp,0.0_dp,1.0_dp]
            call rotate_spin_matrix(smat,tmp,-eul_angle(1),self%projs,atom_index)
        endif
    endif

end subroutine

subroutine def_projs(self,projs)
    class(fplo_model) :: self
    type(projs_type), intent(in) :: projs

    self%projs = projs
    self%projs_defined = .true.

    if (.not. test_projs(projs)) then
        stop 'Projs need to always include both spin-up and spin-down orbitals: &
            the projections must be pairs of orb,orb+1.'
    endif
end subroutine

subroutine create_lmat_fplo(self,k,lmat,atom)
    !--------------------------------------------------------------------------
    !Defines the matrix of the orbital-operator
    !
    !Notes: 
    !   Assumes that.
    !   dimensionless.
    !   FPLO uses cubic-harmonics basis for orbitals.
    !
    !Args:
    !   n_wann: magnitude of the Hamiltonian
    !   atom(optional): number of atom on which the orbital-operator is projected
    !       if atom is not present, no projection is done
    !   projs(optional): must be present if atom is present. defines how the 
    !       wannier orbitals are localized, which defines how the projections are
    !       done. This is outputed by read_projs (Unimplemented)
    !
    !Returns:
    !   lmat: all three components of the Hamiltonian
    !--------------------------------------------------------------------------
    class(fplo_model) :: self
    real(dp), intent(in) :: k(3)
    complex(dp), allocatable, intent(out) :: lmat(:,:,:)
    integer, optional, intent(in) :: atom

    type(projs_type) :: projs

    integer :: i,j,orb,n_wann,atom_index
    real(dp) :: eul_angle(2)
    real(dp) :: new_z(3)
    real(dp) :: lplus,lminus,l,m
    logical :: rotate

    complex(dp), allocatable :: temp(:,:)
    complex(dp) val

    if ((.not. present(atom)) .or. (atom == 0)) then
        atom_index = 0
    else
        atom_index = atom
    end if

    if (atom_index /= 0) then
        if (.not. self%projs_defined) then
            stop 'projs must be defined to use projections'
        end if
        projs = self%projs
    end if

    n_wann = self%n_orb

    allocate(lmat(n_wann,n_wann,3))
    lmat(:,:,:) = 0._dp
    
    ! Define the orbital operator on the spherical harmonic basis
    do i=1,n_wann
        l=self%azimuth_quants(i)
        m=self%mag_quants(i)
        !  l_z
        lmat(i,i,3) = m
        !  l_x, l_y
        if (i <= n_wann-2) then
            lplus = sqrt(l*(l+1._dp)-m*(m+1._dp))
            lmat(i,i+2,1) = lplus*0.5_dp
            lmat(i,i+2,2) = lplus*(0._dp,-1._dp)*0.5_dp
        end if 
        if (i >2) then
            l=self%azimuth_quants(i)
            m=self%mag_quants(i)
            lminus = sqrt(l*(l+1._dp)-m*(m-1._dp))
            lmat(i,i-2,1) = lminus*0.5_dp
            lmat(i,i-2,2) = lminus*(0._dp,1._dp)*0.5_dp
        end if
    end do

    ! >>>>>>>>> For debugging >>>>>>
    ! write(*,*) 'lmat_x'
    ! write(*,*) lmat(25:29:2,25:29:2,1)
    ! write(*,*) 'lmat_y'
    ! write(*,*) lmat(25:29:2,25:29:2,2)
    ! write(*,*) 'lmat_z'
    ! write(*,*) lmat(25:29:2,25:29:2,3)
    ! <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

    rotate = .true.
    if (rotate) then
        !rotate the orbital matrices
        !in FPLO the quantization axis is always rotated to 001
        !The way this is done is according to the source code of FPLO:
        !First: rotate along z axis by eul_angle(1)
        !Second: rotate along new y axis by eul_angle(2)
        !The euler angles are defined below
        eul_angle(2)=acos(min(max(-1.0_dp,self%q_axis(3)),1.0_dp))
        eul_angle(1)=atan2(self%q_axis(2),self%q_axis(1))
        if (atom_index == 0) then
            call rotate_orbital_matrix(lmat,-eul_angle(2),-eul_angle(1),self%azimuth_quants)
        else
            call rotate_orbital_matrix(lmat,-eul_angle(2),-eul_angle(1),self%azimuth_quants,projs,atom)
        endif
    endif

    ! >>>>>>>>> For debugging >>>>>>
    ! write(*,*) '************ Rotation ****************'
    ! write(*,*) 'lmat_x'
    ! write(*,*) lmat(3:8,3:8,1)
    ! write(*,*) 'lmat_y'
    ! write(*,*) lmat(3:8,3:8,2)
    ! write(*,*) 'lmat_z'
    ! write(*,*) lmat(3:8,3:8,3)
    ! stop 'debug'
    ! <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

    ! Convert the spherical harmonic basis to the cubic harmonics basis
    call convert_sperical_to_cubic(lmat,self%azimuth_quants)

    ! >>>>>>>>> For debugging >>>>>>
    ! write(*,*) '************ Conversion ****************'
    ! write(*,*) 'lmat_x'
    ! write(*,*) lmat(25:29:2,25:29:2,1)
    ! write(*,*) 'lmat_y'
    ! write(*,*) lmat(25:29:2,25:29:2,2)
    ! write(*,*) 'lmat_z'
    ! write(*,*) lmat(25:29:2,25:29:2,3)
    ! stop 'debug'
    ! <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
end subroutine


subroutine create_fulllmat_fplo(self,k,vk_ele,w,evecs,lmat,atom)
    !--------------------------------------------------------------------------
    !Defines the matrix of the orbital-operator of both inter- and intra-atomic
    !
    !Notes: 
    !   Assumes that.
    !   dimensionless. Return L in unit of hbar
    !   FPLO uses cubic-harmonics basis for orbitals.
    !
    !Args:
    !   n_wann: dimension of the Hamiltonian
    !   w: Eigenvalues
    !   vk_ele: Velocity operators in eigen-basis (n_wann,n_wann,3)
    !   evecs: eigen vector matrix
    !   atom(optional): number of atom on which the orbital-operator is projected
    !       if atom is not present, no projection is done
    !   projs(optional): must be present if atom is present. defines how the 
    !       wannier orbitals are localized, which defines how the projections are
    !       done. This is outputed by read_projs (Unimplemented)
    !
    !Returns:
    !   lmat: all three components of the Hamiltonian
    !--------------------------------------------------------------------------
    class(fplo_model) :: self
    real(dp), intent(in) :: k(3)
    real(dp), intent(in) :: w(:)
    complex(dp), intent(in) :: vk_ele(:,:,:), evecs(:,:)
    complex(dp), allocatable, intent(out) :: lmat(:,:,:)
    integer, optional, intent(in) :: atom

    type(projs_type) :: projs

    integer :: i,j,q,orb,n_wann,atom_index
    real(dp) :: factor,wqi, wqj, rtmass
    real(dp) :: eul_angle(2)
    real(dp) :: new_z(3)
    logical :: rotate

    complex(dp), allocatable :: temp(:,:)
    complex(dp) val

    if ((.not. present(atom)) .or. (atom == 0)) then
        atom_index = 0
    else
        atom_index = atom
    end if

    if (atom_index /= 0) then
        if (.not. self%projs_defined) then
            stop 'projs must be defined to use projections'
        end if
        projs = self%projs
    end if

    n_wann = self%n_orb

    allocate(lmat(n_wann,n_wann,3))
    lmat(:,:,:) = 0._dp
    
    ! Eq.(5) in A.Pezo, G.Ovalle, and A.Manchon, arXiv:2201.05807v3 (2022)
    rtmass = sqrt(emass)
    do i=1,n_wann
        do j=i,n_wann
            do q=1,n_wann
                if (q /= i .and. q/=j) then
                    wqi = (w(q)-w(i))/rtmass
                    wqj = (w(q)-w(j))/rtmass
                    factor = 0.5_dp*rtmass*(wqi+wqj)*wqi*wqj/(wqi*wqi*wqj*wqj+1.e-16_dp)
                    ! factor = 0.5_dp*emass*(1.0_dp/wqi + 1.0_dp/wqj)
                    lmat(i,j,1) = lmat(i,j,1) + factor*dimag(vk_ele(i,q,2)*vk_ele(q,j,3) - vk_ele(i,q,3)*vk_ele(q,j,2))
                    lmat(i,j,2) = lmat(i,j,2) + factor*dimag(vk_ele(i,q,3)*vk_ele(q,j,1) - vk_ele(i,q,1)*vk_ele(q,j,3))
                    lmat(i,j,3) = lmat(i,j,3) + factor*dimag(vk_ele(i,q,1)*vk_ele(q,j,2) - vk_ele(i,q,2)*vk_ele(q,j,1))
                end if
            end do
            lmat(j,i,1) = lmat(i,j,1)
            lmat(j,i,2) = lmat(i,j,2)
            lmat(j,i,3) = lmat(i,j,3)
        end do
    end do
    ! write(*,*) "----- Created! >>> Check Argebra -----"
    ! Inter-atomic OAM don't need to follow the angular momentum argebra
    ! since they are defined an out-of-isotropic system 
    ! call Check_OAM_Argebra(lmat,n_wann)

    ! ****** Rotate L-matrix *****
    ! Note: Maybe, this L-matrix don't have to rotate manually 
    !       because they were obtained from velocities
    !       which have already been rotated by FPLO code(?)

    ! If we need rotation, we should convert them from eigen-basis to spherical harmonic basis 
    ! Convert L from eigen-basis to orbital basis to rotate
    ! (It may be an inefficient way.)
    ! allocate(temp(n_wann,n_wann))
    ! do i=1,3
    !     call zgemm('N','N',n_wann,n_wann,n_wann,(1.D0,0.D0),evecs(:,:),n_wann,lmat(:,:,i),n_wann,(0.D0,0.D0),temp(:,:),n_wann)
    !     call zgemm('N','C',n_wann,n_wann,n_wann,(1.D0,0.D0),temp(:,:),n_wann,evecs(:,:),n_wann,(0.D0,0.D0),lmat(:,:,i),n_wann)
    ! end do

    ! ! >>>>>>>>> For debugging >>>>>>
    ! write(*,*) 'lmat_x'
    ! write(*,*) lmat(5:14:2,5:14:2,1)
    ! ! write(*,*) 'lmat_y'
    ! ! write(*,*) lmat(5:14:2,5:14:2,2)
    ! write(*,*) 'lmat_z @ cubic'
    ! write(*,*) lmat(5:14:2,5:14:2,3)
    ! stop 'debug1'
    ! ! <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
    ! ! >>>>>>>>> For debugging >>>>>>
    ! write(*,*) 'lmat_x'
    ! write(*,*) lmat(5:14:2,5:14:2,1)
    ! ! write(*,*) 'lmat_y'
    ! ! write(*,*) lmat(5:14:2,5:14:2,2)
    ! write(*,*) 'lmat_z @ spherical'
    ! write(*,*) lmat(5:14:2,5:14:2,3)
    ! ! stop 'debug1'
    ! ! <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
    ! write(*,*) "----- Conv. to spherical >>> Check Argebra -----"
    ! call Check_OAM_Argebra(lmat,n_wann)

    ! rotate = .true.
    ! if (rotate) then
    !     call convert_sperical_to_cubic(lmat,self%azimuth_quants,inverse=.true.)
    !     !rotate the orbital matrices
    !     !in FPLO the quantization axis is always rotated to 001
    !     !The way this is done is according to the source code of FPLO:
    !     !First: rotate along z axis by eul_angle(1)
    !     !Second: rotate along new y axis by eul_angle(2)
    !     !The euler angles are defined below
    !     eul_angle(2)=acos(min(max(-1.0_dp,self%q_axis(3)),1.0_dp))
    !     eul_angle(1)=atan2(self%q_axis(2),self%q_axis(1))
    !     if (atom_index == 0) then
    !         call rotate_orbital_matrix(lmat,-eul_angle(2),-eul_angle(1),self%azimuth_quants)
    !     else
    !         call rotate_orbital_matrix(lmat,-eul_angle(2),-eul_angle(1),self%azimuth_quants,projs,atom)
    !     endif
    !     call convert_sperical_to_cubic(lmat,self%azimuth_quants)
    ! endif
 
end subroutine

subroutine create_vk_dk(self,k,vk_dk)

    class(fplo_model) :: self
    real(dp), intent(in) :: k(3)
    complex(dp), allocatable, intent(out) :: vk_dk(:,:,:,:)

    stop 'not implemented'
end subroutine

subroutine get_latt_vecs_fplo(self,latt_vecs)
    class(fplo_model) :: self
    real(dp) :: latt_vecs(3,3)

    latt_vecs = self%latt_vecs
end subroutine

end module


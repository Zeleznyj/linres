module openmx_model_mod
!--------------------------------------------------------------------------
!Model for the closest Wannier functions (CWFs) of OpenMX 4.0.
!
!Reads the binary filename.CWF.Hop file written by OpenMX 4.0
!(Band_DFT_NonCol_CWF.c) for a non-collinear (+SOC) calculation:
!
!   int32      atomnum, SpinP_switch, N1, N2, N3, TNum_CWFs
!   int32      Num_CWFs(atomnum)        (= 2*number of guiding functions)
!   float64    tv(3,3)                  (rows a1,a2,a3 in Bohr)
!   complex128 Hop(n1,n2,n3)(N*N)       (element (i,j) stored at j*N+i, i.e.
!                                        column-major; Hartree)
!
!The R vectors form a full box l = n - (N-1)/2 (n = 0..N-1) in each direction,
!equal to the SCF k-grid. There are no Wigner-Seitz degeneracies (deg = 1).
!Hop(R)(i,j) = <w_i,0|H|w_j,R> and H(k) = sum_R exp(i k.R) Hop(R), which is the
!convention used in linres.
!
!Placement of the R vectors (model.openmx.placement):
!   "box" (default): every Hop(R) at the R of the OpenMX box, as written by OpenMX.
!   "shortest": every Hop(R) is moved to its shortest lattice images R + N.t
!       (Wigner-Seitz placement, N = box size, t integer). If n images are
!       equally short, each gets Hop(R)/n. Both placements give the same H(k)
!       on the SCF k-grid (odd scf.Kgrid); they differ between the grid points.
!   This does not choose k-points (those are set by calculation.nk).
!   Full explanation: wiki page openmx_model, section "Placement of H(R)".
!
!Spin: with AO guiding functions the CWFs of each atom are ordered as
![N orbitals spin-up, the same N orbitals spin-down] with respect to the global
!z axis of OpenMX. The spin operator is built from this per-atom block structure.
!With HO or MO guiding functions this is not valid, and create_smat stops.
!
!Velocity (tight-binding / diagonal position approximation), as in wann_model:
!   f_type 0: v = 1/hbar dH/dk, H(k) = sum_R exp(ikR) H(R)
!   f_type 1: H(k) = sum_R exp(ik(R+c_m-c_n)) H(R), v = 1/hbar dH/dk
!   f_type 2: H(k) = sum_R exp(ikR) H(R),
!             v_nm = 1/hbar sum_R exp(ikR) i(R+c_m-c_n) H_nm(R)
!The CWF centres c_n are approximated by the positions of the owning atoms.
!
!Input (json):
!   model.model_type: "openmx"
!   model.openmx.hop_file: path to filename.CWF.Hop (required)
!   model.openmx.f_type: 0, 1 or 2 (required)
!   model.openmx.positions: atomic positions [[x,y,z],...] (required for
!       f_type 1 and 2), one row per atom in the order of the OpenMX input
!   model.openmx.positions_unit: "ang" (default), "a.u." or "frac"
!   model.openmx.fermi: Fermi level (chemical potential) in eV. If present,
!       all energies are shifted so that the Fermi level is at 0.
!   model.openmx.guiding: "AO" (default), "HO" or "MO". Only used to decide
!       whether the spin operator can be constructed.
!   model.openmx.placement: "box" (default) or "shortest", see above.
!--------------------------------------------------------------------------
use mpi
use generic_model
use constants
use input, only: parse_input, json_get_matrix, projs_type
use blas95
use json_module

implicit none

!unit conversions as defined in OpenMX (openmx_common.h), so that energies and
!lengths agree exactly with the OpenMX input and outputs
real(dp), parameter, private :: hartree = 27.2113845_dp ![eV]
real(dp), parameter, private :: bohr_omx = 0.529177249_dp ![Ang]
!shortest-image placement: images R + N.t are searched for t in [-search,search]^3,
!and images whose lengths differ by less than tie_tol count as equally short
integer, parameter, private :: image_search = 2
real(dp), parameter, private :: tie_tol = 1e-6_dp ![Ang]

type, extends (gen_model) :: openmx_model

    integer :: n_atoms
    integer :: n_r
    integer :: ncell(3)
    integer, allocatable :: num_cwfs(:)     !CWFs per atom (both spins)
    integer, allocatable :: rpts(:,:)       !R vectors in lattice coordinates
    real(dp), allocatable :: rcart(:,:)     !R vectors in Ang
    complex(dp), allocatable :: Hr(:,:,:)   !Hr(r,n,m) = <n0|H|mR> in eV (only during init)
    real(dp) :: latt_vecs(3,3)              !lattice vectors as columns, Ang

    !half R-box used for the Fourier transforms: R = 0 and one R of each (R,-R) pair,
    !Hh(r,n,m) = w_r * H_nm(R_r) with w = 1/2 for R = 0, so that
    !H(k) = X + X^dagger with X = sum_r exp(ikR_r) Hh(r)
    integer :: n_rh
    real(dp), allocatable :: rcart_h(:,:)
    complex(dp), allocatable :: Hh(:,:,:)

    !cache of H0(k) = sum_R exp(ikR) H(R) and dH0/dk_j for the last k
    logical :: cache_valid = .false.
    real(dp) :: cache_k(3)
    complex(dp), allocatable :: cache_H0(:,:), cache_dH0(:,:,:)

    logical :: have_pos
    real(dp), allocatable :: pos(:,:)       !atomic positions (3,n_atoms), Ang
    real(dp), allocatable :: centers(:,:)   !orbital centres (3,n_orb), Ang
    integer, allocatable :: orb_atom(:)     !atom of each orbital
    integer, allocatable :: orb_spin(:)     !+1 up, -1 down (global z)
    integer, allocatable :: orb_partner(:)  !orbital with the opposite spin

    real(dp) :: fermi
    character(len=:), allocatable :: hop_file
    character(len=:), allocatable :: guiding
    character(len=:), allocatable :: pos_unit
    character(len=:), allocatable :: placement  !"box" or "shortest"

    type(projs_type) :: projs
    logical :: projs_defined = .false.

    contains
        procedure :: init
        procedure :: create_smat
        procedure :: create_Hk
        procedure :: create_vk
        procedure :: create_vk_dk
        procedure :: def_projs
        procedure :: get_latt_vecs => get_latt_vecs_openmx
        procedure, private :: read_openmx_input
        procedure, private :: read_hop
        procedure, private :: bcast_data
        procedure, private :: setup_orbitals
        procedure, private :: place_shortest_images
        procedure, private :: build_half_box
        procedure, private :: fourier_H0
end type

contains

subroutine read_openmx_input(self)
    class(openmx_model) :: self

    type(json_file) :: json
    logical :: found
    character(len=:), allocatable :: variable_path

    json = parse_input()

    call json%get('model.openmx.hop_file',self%hop_file,found)
    if (.not. found) stop 'model.openmx.hop_file must be present'

    call json%get('model.openmx.f_type',self%f_type,found)
    if (.not. found) stop 'model.openmx.f_type must be present (0, 1 or 2)'
    if (self%f_type < 0 .or. self%f_type > 2) stop 'model.openmx.f_type must be 0, 1 or 2'

    variable_path = 'model.openmx.positions'
    call json_get_matrix(json,variable_path,self%pos,found,trans=.true.)
    self%have_pos = found
    if (found) then
        if (size(self%pos,1) /= 3) stop 'wrong dimension of model.openmx.positions'
        call json%get('model.openmx.positions_unit',self%pos_unit,found)
        if (.not. found) self%pos_unit = 'ang'
        if (self%pos_unit /= 'ang' .and. self%pos_unit /= 'a.u.' .and. self%pos_unit /= 'frac') then
            stop 'model.openmx.positions_unit must be "ang", "a.u." or "frac"'
        endif
        !the conversion to Ang is done in init, after the lattice vectors are known
    else
        if (self%f_type /= 0) stop 'model.openmx.positions are required for f_type 1 and 2'
    endif

    call json%get('model.openmx.fermi',self%fermi,found)
    if (.not. found) self%fermi = 0._dp

    call json%get('model.openmx.guiding',self%guiding,found)
    if (.not. found) self%guiding = 'AO'
    if (self%guiding /= 'AO' .and. self%guiding /= 'HO' .and. self%guiding /= 'MO') then
        stop 'model.openmx.guiding must be "AO", "HO" or "MO"'
    endif

    call json%get('model.openmx.placement',self%placement,found)
    if (.not. found) self%placement = 'box'
    if (self%placement /= 'box' .and. self%placement /= 'shortest') then
        stop 'model.openmx.placement must be "box" or "shortest"'
    endif

end subroutine

subroutine read_hop(self)
    !--------------------------------------------------------------------------
    !Reads the binary .CWF.Hop file. Called on rank 0 only.
    !--------------------------------------------------------------------------
    class(openmx_model) :: self

    integer :: u,ios,i,n1,n2,n3,r_i,n
    integer(4) :: hdr(6)
    integer(4), allocatable :: ncwf4(:)
    real(dp) :: tv(3,3)
    integer(8) :: fsize,expected
    complex(dp), allocatable :: buf(:,:)

    open(newunit=u,file=self%hop_file,access='stream',form='unformatted', &
        status='old',action='read',iostat=ios)
    if (ios /= 0) then
        write(*,*) 'cannot open ', self%hop_file
        call fatal('openmx_model: cannot open hop_file')
    endif
    inquire(unit=u,size=fsize)

    read(u) hdr
    self%n_atoms = hdr(1)
    self%ncell = hdr(3:5)
    self%n_orb = hdr(6)

    if (self%n_atoms < 1 .or. self%n_atoms > 100000 .or. self%n_orb < 1 .or. any(self%ncell < 1)) then
        write(*,*) 'header:', hdr
        call fatal('openmx_model: unreasonable header in .CWF.Hop (wrong endianness or format?)')
    endif
    if (hdr(2) /= 3) then
        write(*,*) 'SpinP_switch =', hdr(2)
        call fatal('openmx_model: only non-collinear calculations (SpinP_switch = 3) are supported')
    endif

    self%n_r = product(self%ncell)
    n = self%n_orb
    expected = 4_8*(6+self%n_atoms) + 8_8*9 + 16_8*int(n,8)*int(n,8)*int(self%n_r,8)
    if (fsize /= expected) then
        write(*,*) 'file size', fsize, 'expected', expected
        call fatal('openmx_model: .CWF.Hop has unexpected size')
    endif

    allocate(ncwf4(self%n_atoms))
    read(u) ncwf4
    allocate(self%num_cwfs(self%n_atoms))
    self%num_cwfs = ncwf4
    if (sum(self%num_cwfs) /= n) call fatal('openmx_model: sum(Num_CWFs) /= TNum_CWFs')

    !tv(i,:) = a_i, stored row by row; in Fortran reading tv gives tv(:,i) = a_i
    read(u) tv
    self%latt_vecs = tv * bohr_omx

    allocate(self%rpts(3,self%n_r))
    allocate(self%Hr(self%n_r,n,n))
    allocate(buf(n,n))

    r_i = 0
    do n1=0,self%ncell(1)-1
        do n2=0,self%ncell(2)-1
            do n3=0,self%ncell(3)-1
                r_i = r_i + 1
                !same convention as in OpenMX (C integer division)
                self%rpts(1,r_i) = n1 - (self%ncell(1)-1)/2
                self%rpts(2,r_i) = n2 - (self%ncell(2)-1)/2
                self%rpts(3,r_i) = n3 - (self%ncell(3)-1)/2
                !buf(i,j) = Hop[j*N+i] (column-major)
                read(u) buf
                self%Hr(r_i,:,:) = buf * hartree
            end do
        end do
    end do
    close(u)

    if (any(mod(self%ncell,2) == 0) .and. self%placement == 'box') then
        write(*,*) 'WARNING: even number of cells in the .CWF.Hop R-box,', self%ncell
        write(*,*) '         the box is not symmetric around R=0; use an odd scf.Kgrid'
    endif

end subroutine

subroutine fatal(msg)
    !stop from rank 0 only (other ranks wait in mpi_bcast), so abort all ranks
    character(*), intent(in) :: msg
    integer :: ierr
    write(*,*) 'ERROR: ', msg
    call mpi_abort(mpi_comm_world,1,ierr)
    stop
end subroutine

subroutine bcast_data(self)
    class(openmx_model) :: self

    integer :: ierr,rank,ibuf(5)

    call mpi_comm_rank(mpi_comm_world,rank,ierr)
    if (rank == 0) then
        ibuf = [self%n_atoms, self%n_orb, self%ncell(1), self%ncell(2), self%ncell(3)]
    endif
    call mpi_bcast(ibuf,5,mpi_integer,0,mpi_comm_world,ierr)
    if (rank /= 0) then
        self%n_atoms = ibuf(1)
        self%n_orb = ibuf(2)
        self%ncell = ibuf(3:5)
        self%n_r = product(self%ncell)
        allocate(self%num_cwfs(self%n_atoms))
        allocate(self%rpts(3,self%n_r))
        allocate(self%Hr(self%n_r,self%n_orb,self%n_orb))
    endif
    call mpi_bcast(self%num_cwfs,self%n_atoms,mpi_integer,0,mpi_comm_world,ierr)
    call mpi_bcast(self%rpts,3*self%n_r,mpi_integer,0,mpi_comm_world,ierr)
    call mpi_bcast(self%latt_vecs,9,mpi_double_precision,0,mpi_comm_world,ierr)
    call mpi_bcast(self%Hr,self%n_r*self%n_orb*self%n_orb,mpi_double_complex,0,mpi_comm_world,ierr)

end subroutine

subroutine setup_orbitals(self)
    !--------------------------------------------------------------------------
    !Atom, centre and spin labels of the CWFs.
    !AO guiding: per atom block of size Num_CWFs = 2*N: N spin-up, then N spin-down
    !--------------------------------------------------------------------------
    class(openmx_model) :: self

    integer :: a,i,o,nh,off

    allocate(self%orb_atom(self%n_orb))
    allocate(self%orb_spin(self%n_orb))
    allocate(self%orb_partner(self%n_orb))
    allocate(self%centers(3,self%n_orb))

    off = 0
    do a=1,self%n_atoms
        if (mod(self%num_cwfs(a),2) /= 0) call odd_cwfs_error(a,self%num_cwfs(a))
        nh = self%num_cwfs(a)/2
        do i=1,self%num_cwfs(a)
            o = off + i
            self%orb_atom(o) = a
            if (i <= nh) then
                self%orb_spin(o) = 1
                self%orb_partner(o) = o + nh
            else
                self%orb_spin(o) = -1
                self%orb_partner(o) = o - nh
            endif
        end do
        off = off + self%num_cwfs(a)
    end do

    self%centers = 0._dp
    if (self%have_pos) then
        do o=1,self%n_orb
            self%centers(:,o) = self%pos(:,self%orb_atom(o))
        end do
    endif

end subroutine

subroutine odd_cwfs_error(entry_index,cwf_count)
    !Explains why an odd number of CWFs per atom cannot be used, then stops.
    integer, intent(in) :: entry_index,cwf_count
    integer :: rank,ierr

    call mpi_comm_rank(mpi_comm_world,rank,ierr)
    if (rank == 0) then
        write(*,*) 'ERROR: entry', entry_index, 'of Num_CWFs in the .CWF.Hop file has', cwf_count, 'CWFs.'
        write(*,*) '  With AO or HO guiding every orbital has a spin-up and a spin-down CWF,'
        write(*,*) '  so this number must be even.'
        write(*,*) '  An odd number usually means the file was made with CWF.Guiding.Orbitals MO,'
        write(*,*) '  where the entries are atom groups and MOs. MO guiding is not supported.'
    endif
    stop 'openmx_model: odd number of CWFs (MO guiding is not supported)'
end subroutine

subroutine init(self)
    class(openmx_model) :: self

    integer :: rank,ierr,i,a
    real(dp) :: f(3)

    call mpi_comm_rank(mpi_comm_world,rank,ierr)

    call self%read_openmx_input()

    if (rank == 0) call self%read_hop()
    call self%bcast_data()

    !convert the positions to Cartesian Ang
    if (self%have_pos) then
        if (size(self%pos,2) /= self%n_atoms) then
            if (rank == 0) write(*,*) 'positions:', size(self%pos,2), 'atoms in .CWF.Hop:', self%n_atoms
            stop 'openmx_model: number of positions does not match the number of atoms'
        endif
        if (self%pos_unit == 'a.u.') then
            self%pos = self%pos * bohr_omx
        elseif (self%pos_unit == 'frac') then
            do a=1,self%n_atoms
                f = self%pos(:,a)
                self%pos(:,a) = f(1)*self%latt_vecs(:,1) + f(2)*self%latt_vecs(:,2) + f(3)*self%latt_vecs(:,3)
            end do
        endif
    endif

    call self%setup_orbitals()

    if (self%placement == 'shortest') call self%place_shortest_images()

    !Cartesian R vectors
    allocate(self%rcart(3,self%n_r))
    do i=1,self%n_r
        self%rcart(:,i) = self%rpts(1,i)*self%latt_vecs(:,1) + self%rpts(2,i)*self%latt_vecs(:,2) &
            + self%rpts(3,i)*self%latt_vecs(:,3)
    end do

    !shift the Fermi level to zero
    if (abs(self%fermi) > 0._dp) then
        do i=1,self%n_r
            if (all(self%rpts(:,i) == 0)) then
                do a=1,self%n_orb
                    self%Hr(i,a,a) = self%Hr(i,a,a) - self%fermi
                end do
            endif
        end do
    endif

    call self%build_half_box()

    if (rank == 0) then
        write(*,*) 'OpenMX CWF model'
        write(*,*) '  hop_file:  ', self%hop_file
        write(*,*) '  atoms:     ', self%n_atoms
        write(*,*) '  CWFs:      ', self%n_orb
        write(*,*) '  CWFs/atom: ', self%num_cwfs
        write(*,*) '  R-box:     ', self%ncell, ' (', self%n_rh, ' R used after H(-R)=H(R)^+ )'
        if (self%placement == 'shortest') then
            write(*,*) '  placement: shortest images (', self%n_r, ' R vectors)'
        endif
        write(*,*) '  f_type:    ', self%f_type
        write(*,*) '  guiding:   ', self%guiding
        write(*,*) '  E_F shift: ', self%fermi, ' eV'
        write(*,*) '  lattice vectors (Ang):'
        do i=1,3
            write(*,'(4X,3F14.8)') self%latt_vecs(:,i)
        end do
        if (self%have_pos) then
            write(*,*) '  atomic positions (Ang):'
            do a=1,self%n_atoms
                write(*,'(4X,I5,3F14.8)') a, self%pos(:,a)
            end do
        endif
    endif

end subroutine

subroutine build_half_box(self)
    !--------------------------------------------------------------------------
    !Keeps R = 0 and one R of each (R,-R) pair (first nonzero component > 0),
    !using H(-R) = H(R)^dagger. R vectors without a -R partner (only for an even
    !R-box) are kept with weight 1/2, i.e. their contribution is Hermitised.
    !Deallocates the full Hr.
    !--------------------------------------------------------------------------
    class(openmx_model) :: self

    integer :: i,j,nh,rank,ierr,pm,nopart
    integer, allocatable :: partner(:)
    logical, allocatable :: keep(:)
    real(dp), allocatable :: w(:)
    real(dp) :: herr

    call mpi_comm_rank(mpi_comm_world,rank,ierr)
    allocate(keep(self%n_r),w(self%n_r))
    call find_partners(self%rpts,partner)

    herr = 0._dp
    nopart = 0
    do i=1,self%n_r
        if (all(self%rpts(:,i) == 0)) then
            keep(i) = .true.; w(i) = 0.5_dp
        elseif (partner(i) == 0) then
            keep(i) = .true.; w(i) = 0.5_dp
            nopart = nopart + 1
        else
            pm = first_nonzero(self%rpts(:,i))
            keep(i) = (pm > 0)
            w(i) = 1._dp
            if (keep(i)) herr = max(herr, maxval(abs(self%Hr(partner(i),:,:) - &
                transpose(conjg(self%Hr(i,:,:))))))
        endif
    end do
    if (rank == 0) then
        if (herr > 1e-8_dp) write(*,*) 'WARNING: max |H(-R) - H(R)^+| =', herr, ' eV'
        if (nopart > 0) write(*,*) 'WARNING:', nopart, 'R vectors without a -R partner (hermitised)'
    endif

    nh = count(keep)
    self%n_rh = nh
    allocate(self%Hh(nh,self%n_orb,self%n_orb), self%rcart_h(3,nh))
    j = 0
    do i=1,self%n_r
        if (.not. keep(i)) cycle
        j = j + 1
        self%Hh(j,:,:) = w(i) * self%Hr(i,:,:)
        self%rcart_h(:,j) = self%rcart(:,i)
    end do
    deallocate(self%Hr)
    allocate(self%cache_H0(self%n_orb,self%n_orb), self%cache_dH0(self%n_orb,self%n_orb,3))
    self%cache_valid = .false.

contains
    integer function first_nonzero(r)
        integer, intent(in) :: r(3)
        integer :: l
        first_nonzero = 0
        do l=1,3
            if (r(l) /= 0) then
                first_nonzero = sign(1,r(l))
                return
            endif
        end do
    end function
end subroutine

subroutine find_partners(rpts,partner)
    !--------------------------------------------------------------------------
    !partner(i) = index j with rpts(:,j) = -rpts(:,i), or 0 if there is none.
    !Uses a lookup table over the bounding box of the R vectors, so it works
    !for the OpenMX box and for the shortest-image placement.
    !--------------------------------------------------------------------------
    integer, intent(in) :: rpts(:,:)
    integer, allocatable, intent(out) :: partner(:)

    integer :: i,lo(3),hi(3),m(3)
    integer, allocatable :: lookup(:,:,:)

    lo = minval(rpts,dim=2)
    hi = maxval(rpts,dim=2)
    allocate(lookup(lo(1):hi(1),lo(2):hi(2),lo(3):hi(3)))
    lookup = 0
    do i=1,size(rpts,2)
        lookup(rpts(1,i),rpts(2,i),rpts(3,i)) = i
    end do

    allocate(partner(size(rpts,2)))
    partner = 0
    do i=1,size(rpts,2)
        m = -rpts(:,i)
        if (all(m >= lo) .and. all(m <= hi)) partner(i) = lookup(m(1),m(2),m(3))
    end do
end subroutine

subroutine place_shortest_images(self)
    !--------------------------------------------------------------------------
    !Shortest-image placement: replaces every box vector R by its shortest
    !images R + N.t (N = ncell); n equally short images each get H(R)/n.
    !Replaces rpts, Hr and n_r. Must be called before rcart is built.
    !--------------------------------------------------------------------------
    class(openmx_model) :: self

    integer :: i,j,c,n_new,n_img
    integer :: images(3,(2*image_search+1)**3)
    integer, allocatable :: new_rpts(:,:)
    complex(dp), allocatable :: new_Hr(:,:,:)

    !first pass: count the images
    n_new = 0
    do i=1,self%n_r
        call shortest_images(self%rpts(:,i),self%ncell,self%latt_vecs,images,n_img)
        n_new = n_new + n_img
    end do

    !second pass: fill the new arrays
    allocate(new_rpts(3,n_new),new_Hr(n_new,self%n_orb,self%n_orb))
    c = 0
    do i=1,self%n_r
        call shortest_images(self%rpts(:,i),self%ncell,self%latt_vecs,images,n_img)
        do j=1,n_img
            c = c + 1
            new_rpts(:,c) = images(:,j)
            new_Hr(c,:,:) = self%Hr(i,:,:) / dble(n_img)
        end do
    end do

    call move_alloc(new_rpts,self%rpts)
    call move_alloc(new_Hr,self%Hr)
    self%n_r = n_new
end subroutine

subroutine shortest_images(r,ncell,latt_vecs,images,n_img)
    !--------------------------------------------------------------------------
    !The shortest vectors among r + ncell*t, t in [-image_search,image_search]^3
    !(lattice coordinates). Lengths within tie_tol count as equal.
    !--------------------------------------------------------------------------
    integer, intent(in) :: r(3),ncell(3)
    real(dp), intent(in) :: latt_vecs(3,3)
    integer, intent(out) :: images(:,:)
    integer, intent(out) :: n_img

    integer :: t1,t2,t3,c,j
    integer :: candidates(3,(2*image_search+1)**3)
    real(dp) :: lengths((2*image_search+1)**3),shortest

    c = 0
    do t1=-image_search,image_search
        do t2=-image_search,image_search
            do t3=-image_search,image_search
                c = c + 1
                candidates(:,c) = r + ncell*[t1,t2,t3]
                lengths(c) = norm2(matmul(latt_vecs,dble(candidates(:,c))))
            end do
        end do
    end do

    shortest = minval(lengths)
    n_img = 0
    do j=1,c
        if (lengths(j) < shortest + tie_tol) then
            n_img = n_img + 1
            images(:,n_img) = candidates(:,j)
        endif
    end do
end subroutine

subroutine fourier_H0(self,k,nder,res)
    !--------------------------------------------------------------------------
    !res(:,:,1)   = H0(k) = sum_R exp(ikR) H(R)
    !res(:,:,1+j) = dH0/dk_j,                               j=1..3 (nder >= 1)
    !res(:,:,4+l) = d2H0/dk_a dk_b, l over (11,22,33,12,13,23)    (nder >= 2)
    !all as full Hermitian matrices, in one pass over Hh (a single zgemm)
    !--------------------------------------------------------------------------
    class(openmx_model) :: self
    real(dp), intent(in) :: k(3)
    integer, intent(in) :: nder
    complex(dp), intent(out) :: res(:,:,:)

    integer :: nc,i,j,l,n
    integer, parameter :: ia(6) = [1,2,3,1,1,2], ib(6) = [1,2,3,2,3,3]
    complex(dp), allocatable :: P(:,:), C(:,:,:)
    complex(dp) :: e
    real(dp) :: r(3)

    n = self%n_orb
    nc = 1
    if (nder >= 1) nc = 4
    if (nder >= 2) nc = 10
    allocate(P(self%n_rh,nc), C(n,n,nc))
    do i=1,self%n_rh
        r = self%rcart_h(:,i)
        e = exp(ii*dot_product(k,r))
        P(i,1) = e
        if (nder >= 1) P(i,2:4) = ii*r*e
        if (nder >= 2) then
            do l=1,6
                P(i,4+l) = -r(ia(l))*r(ib(l))*e
            end do
        endif
    end do
    !C(nm,c) = sum_r Hh(r,nm) P(r,c)
    call zgemm('T','N',n*n,nc,self%n_rh,(1._dp,0._dp),self%Hh,self%n_rh,P,self%n_rh, &
        (0._dp,0._dp),C,n*n)
    do l=1,nc
        res(:,:,l) = C(:,:,l) + transpose(conjg(C(:,:,l)))
    end do
end subroutine

subroutine update_cache(self,k)
    class(openmx_model) :: self
    real(dp), intent(in) :: k(3)
    complex(dp), allocatable :: res(:,:,:)

    if (self%cache_valid) then
        if (all(k == self%cache_k)) return
    endif
    allocate(res(self%n_orb,self%n_orb,4))
    call self%fourier_H0(k,1,res)
    self%cache_H0 = res(:,:,1)
    self%cache_dH0 = res(:,:,2:4)
    self%cache_k = k
    self%cache_valid = .true.
end subroutine

subroutine create_Hk(self,k,Hk)
    !--------------------------------------------------------------------------
    !H(k)_nm = sum_R exp(ik.R) H_nm(R) (f_type 0,2), with an extra
    !exp(ik.(c_m-c_n)) for f_type 1. The full Hermitian matrix is returned.
    !dH/dk is computed in the same pass and cached for create_vk.
    !--------------------------------------------------------------------------
    class(openmx_model) :: self
    real(dp), intent(in) :: k(3)
    complex(dp), allocatable, intent(out) :: Hk(:,:)

    integer :: n,m

    call update_cache(self,k)
    allocate(Hk(self%n_orb,self%n_orb))
    Hk = self%cache_H0
    if (self%f_type == 1) then
        do m=1,self%n_orb
            do n=1,self%n_orb
                Hk(n,m) = Hk(n,m) * exp(ii*dot_product(k,self%centers(:,m)-self%centers(:,n)))
            end do
        end do
    endif

end subroutine

subroutine create_vk(self,k,vk,ind)
    !--------------------------------------------------------------------------
    !Velocity operator, see the module header for the f_type definitions.
    !   f_type 0: v = dH0/dk / hbar
    !   f_type 2: v_nm = (dH0/dk_nm + i (c_m-c_n) H0_nm) / hbar
    !   f_type 1: v_nm = exp(ik(c_m-c_n)) (dH0/dk_nm + i (c_m-c_n) H0_nm) / hbar
    !Units: Ang/s (as in the other models).
    !--------------------------------------------------------------------------
    class(openmx_model) :: self
    real(dp), intent(in) :: k(3)
    complex(dp), allocatable, intent(out) :: vk(:,:,:)
    integer, intent(in), optional :: ind

    integer :: j,n,m
    real(dp) :: rh(3)

    call update_cache(self,k)
    allocate(vk(self%n_orb,self%n_orb,3))
    vk = 0._dp
    do j=1,3
        if (present(ind)) then
            if (ind /= j) cycle
        endif
        vk(:,:,j) = self%cache_dH0(:,:,j)
        if (self%f_type /= 0) then
            do m=1,self%n_orb
                do n=1,self%n_orb
                    rh = self%centers(:,m) - self%centers(:,n)
                    vk(n,m,j) = vk(n,m,j) + ii*rh(j)*self%cache_H0(n,m)
                    if (self%f_type == 1) vk(n,m,j) = vk(n,m,j) * exp(ii*dot_product(k,rh))
                end do
            end do
        endif
    end do
    vk = vk / hbar

end subroutine

subroutine create_vk_dk(self,k,vk_dk)
    !--------------------------------------------------------------------------
    !vk_dk(:,:,i,j) = 1/hbar^2 d^2H/dk_i dk_j, consistent with wann_model.
    !Implemented for f_type 0 and 1, where v = 1/hbar dH/dk exactly.
    !f_type 1: d2H1 = exp(ik.D) (d2H0 + i D_i dH0_j + i D_j dH0_i - D_i D_j H0)
    !--------------------------------------------------------------------------
    class(openmx_model) :: self
    real(dp), intent(in) :: k(3)
    complex(dp), allocatable, intent(out) :: vk_dk(:,:,:,:)

    integer :: i,j,l,n,m
    integer, parameter :: ia(6) = [1,2,3,1,1,2], ib(6) = [1,2,3,2,3,3]
    complex(dp), allocatable :: res(:,:,:)
    real(dp) :: rh(3)

    if (self%f_type == 2) stop 'openmx_model: create_vk_dk not implemented for f_type 2'

    allocate(res(self%n_orb,self%n_orb,10))
    call self%fourier_H0(k,2,res)
    allocate(vk_dk(self%n_orb,self%n_orb,3,3))
    do l=1,6
        vk_dk(:,:,ia(l),ib(l)) = res(:,:,4+l)
        vk_dk(:,:,ib(l),ia(l)) = res(:,:,4+l)
    end do
    if (self%f_type == 1) then
        do i=1,3
            do j=1,3
                do m=1,self%n_orb
                    do n=1,self%n_orb
                        rh = self%centers(:,m) - self%centers(:,n)
                        vk_dk(n,m,i,j) = exp(ii*dot_product(k,rh)) * ( vk_dk(n,m,i,j) &
                            + ii*rh(i)*res(n,m,1+j) + ii*rh(j)*res(n,m,1+i) - rh(i)*rh(j)*res(n,m,1) )
                    end do
                end do
            end do
        end do
    endif
    vk_dk = vk_dk / hbar / hbar

end subroutine

subroutine create_smat(self,k,smat,atom)
    !--------------------------------------------------------------------------
    !Spin operator sigma (no factor 1/2) in the CWF basis, full Hermitian matrix.
    !Built from the per-atom [up..., down...] blocks of AO guiding functions,
    !spin quantised along the global z axis of OpenMX.
    !If atom is present and nonzero, the operator is restricted to the orbitals
    !of projection 'atom' as given in model.def_projections.
    !--------------------------------------------------------------------------
    class(openmx_model) :: self
    real(dp), intent(in) :: k(3)
    complex(dp), allocatable, intent(out) :: smat(:,:,:)
    integer, optional, intent(in) :: atom

    integer :: atom_index,i,o
    logical, allocatable :: use_orb(:)

    if (self%guiding /= 'AO') then
        stop 'openmx_model: the spin operator is only available for AO guiding functions'
    endif

    atom_index = 0
    if (present(atom)) atom_index = atom

    allocate(use_orb(self%n_orb))
    if (atom_index == 0) then
        use_orb = .true.
    else
        if (.not. self%projs_defined) stop 'projs must be defined to use projections'
        use_orb = .false.
        do i=1,self%projs%n_orbs(atom_index)
            use_orb(self%projs%orbs(i,atom_index)) = .true.
        end do
    endif

    allocate(smat(self%n_orb,self%n_orb,3))
    smat = 0._dp

    do o=1,self%n_orb
        if (.not. use_orb(o)) cycle
        smat(o,o,3) = dble(self%orb_spin(o))
        if (self%orb_spin(o) == 1) then
            i = self%orb_partner(o)
            !sigma_x
            smat(o,i,1) = 1._dp
            smat(i,o,1) = 1._dp
            !sigma_y: <up|sigma_y|down> = -i
            smat(o,i,2) = (0._dp,-1._dp)
            smat(i,o,2) = (0._dp,1._dp)
        endif
    end do

end subroutine

subroutine def_projs(self,projs)
    !--------------------------------------------------------------------------
    !Defines projections. Each projection must contain both spin partners of
    !every orbital it contains.
    !--------------------------------------------------------------------------
    class(openmx_model) :: self
    type(projs_type), intent(in) :: projs

    integer :: a,i,o

    do a=1,projs%n_atoms
        do i=1,projs%n_orbs(a)
            o = projs%orbs(i,a)
            if (o < 1 .or. o > self%n_orb) stop 'openmx_model: orbital index in def_projections out of range'
            if (.not. any(projs%orbs(1:projs%n_orbs(a),a) == self%orb_partner(o))) then
                write(*,*) 'projection', a, 'orbital', o, 'is missing its spin partner', self%orb_partner(o)
                stop 'openmx_model: projections must contain both spin components'
            endif
        end do
    end do

    self%projs = projs
    self%projs_defined = .true.

end subroutine

subroutine get_latt_vecs_openmx(self,latt_vecs)
    class(openmx_model) :: self
    real(dp) :: latt_vecs(3,3)

    latt_vecs = self%latt_vecs
end subroutine

end module

module openmx_pao_model_mod
!--------------------------------------------------------------------------
!Linear response directly in the non-orthogonal pseudo-atomic-orbital (PAO)
!basis of OpenMX, without Wannierization (model_type "openmx_pao").
!
!The model is read from System.pao.bin, written by
!python_scripts/openmx_scfout.py from the OpenMX .scfout file
!(see the wiki page OpenMX_PAO_code for the file format and conventions).
!
!Conventions:
!   basis orbital i in cell R: phi_iR(r) = phi_i(r - tau_i - R)
!   H_ij(R) = <phi_i0|H|phi_jR>, S_ij(R) = <phi_i0|phi_jR>,
!   Y^a(R) = <phi_i0|r_a|phi_jR> - 1/2 R_a S_ij(R)  (bond-centred position)
!   M(k) = sum_R exp(ik.R) M(R)  (phases with R only)
!   spinor basis: all n_orb_file orbitals up, then all down (global z axis);
!   the overlap is S = S_orb (x) 1_spin.
!   Eigenvectors are the columns of C with H C = S C E and C^dagger S C = 1.
!
!All operators enter through their basis matrices A_ij(k) = <chi_ik|A|chi_jk>;
!eigenbasis matrix elements are C^dagger A C. Products of operators are formed
!from eigenbasis matrices (quantity_ops), never from basis matrices.
!
!Velocity (v_type):
!   hbar v_nm = [C^+(dH - 1/2(E_n+E_m) dS)C]_nm + i(E_n-E_m)[C^+ X C]_nm
!   full:    X(k) = sum_R exp(ikR) Y(R)
!   centres: X_ij(k) = 1/2 (tau_i + tau_j) S_ij(k)
!   dHdk:    X = 0
!Spin: sigma = S_orb (x) sigma_Pauli; atom projections Mulliken (default) or
!   Loewdin. Orbital angular momentum: L = S^1/2 Lambda S^1/2 with Lambda the
!   on-site L matrices of the real harmonics (atom-centred approximation).
!Generalized eigenproblem: canonical orthogonalization with OpenMX's penalty
!   (default) or Cholesky, see geneigen in eval_k_helpers.
!
!Input (json):
!   model.model_type: "openmx_pao"
!   model.openmx_pao.pao_file: path to System.pao.bin (required)
!   model.openmx_pao.v_type: "full" (default), "centres" or "dHdk"
!   model.openmx_pao.projection: "mulliken" (default) or "lowdin"
!   model.openmx_pao.eig_method: "canonical" (default) or "cholesky"
!   model.openmx_pao.s_cut: overlap eigenvalue threshold (default: from the file)
!   model.openmx_pao.fermi: Fermi level in eV (default: from the file); energies
!       are shifted so that the Fermi level is at 0
!   model.def_projections: orbital lists (1-based spinor indices); every
!       projection must contain both spin copies of its orbitals
!--------------------------------------------------------------------------
use mpi
use generic_model
use constants
use input, only: parse_input, projs_type
use eval_k_helpers, only: geneigen, mat_ele, mat_ele_orb, sqrt_overlap, tic, toc
use json_module
use rspace_ft, only: rspace_ft_t

implicit none

private
public :: openmx_pao_model, create_Sk, real_harmonic_lmat

character(len=16), parameter :: pao_magic = 'LINRES_PAO_V1   '

type, extends (gen_model) :: openmx_pao_model

    integer :: n_atoms
    integer :: nf                          !orbitals in the file (n_orb = 2*nf)
    integer :: spin_mode
    integer :: n_r
    real(dp) :: latt_vecs(3,3)             !lattice vectors as columns, Ang
    real(dp), allocatable :: pos(:,:)      !atomic positions (3,n_atoms), Ang
    integer, allocatable :: orb_atom(:), orb_l(:), orb_mul(:), orb_m(:)
    real(dp), allocatable :: tau(:,:)      !orbital centres (3,nf), Ang
    integer, allocatable :: rpts(:,:)      !(3,n_r)
    real(dp) :: fermi, fermi_file, s_cut
    character(len=:), allocatable :: pao_file, v_type, projection, eig_method

    !Fourier transforms (one R of each (R,-R) pair is kept, see rspace_ft)
    integer :: n_rh
    type(rspace_ft_t) :: ftH               !H (2nf,2nf), eV, shifted by -E_F S
    type(rspace_ft_t) :: ftS               !S_orb (nf,nf)
    type(rspace_ft_t) :: ftY               !Y (nf,nf) x 3, Ang

    !cache for the last k
    real(dp) :: ck(3)
    logical :: c_valid = .false., c_d2 = .false., c_pb = .false.
    logical :: want_d2 = .false.           !fuse second derivatives into the first pass
    complex(dp), allocatable :: cH(:,:), cdH(:,:,:), cd2H(:,:,:)
    complex(dp), allocatable :: cS(:,:), cdS(:,:,:), cd2S(:,:,:), cX(:,:,:)
    complex(dp), allocatable :: cU(:,:), cShalf(:,:)
    real(dp), allocatable :: cseig(:)
    logical :: c_shalf = .false., c_eigs = .false.
    complex(dp), allocatable :: cSC(:,:)   !(S_orb (x) 1) C
    logical :: c_sc = .false.
    complex(dp), allocatable :: cP(:,:,:), cB(:,:,:)  !C^+ dH C, C^+ dS C

    !on-site orbital angular momentum Lambda (nf,nf,3)
    logical :: have_lambda = .false.
    complex(dp), allocatable :: lambda(:,:,:)

    !projections
    type(projs_type) :: projs
    logical :: projs_defined = .false.

    !statistics of the generalized eigenproblem (per rank)
    integer :: n_k_total = 0, n_k_pen = 0, n_k_dec = 0, n_chol_fallback = 0
    real(dp) :: s_min_seen = huge(1._dp)

    contains
        procedure :: init
        procedure :: init_params
        procedure :: create_smat
        procedure :: create_lmat => create_lmat_pao
        procedure :: create_Hk
        procedure :: create_vk
        procedure :: create_vk_dk
        procedure :: def_projs
        procedure :: get_latt_vecs => get_latt_vecs_pao
        procedure :: diagonalize => diagonalize_pao
        procedure :: velocity_ele => velocity_ele_pao
        procedure :: spin_ele => spin_ele_pao
        procedure :: band_curvature => band_curvature_pao
        procedure :: report => report_pao
        procedure, private :: read_pao_input
        procedure, private :: read_pao_file
        procedure, private :: update_cache
        procedure, private :: proj_mask
        procedure, private :: build_lambda
end type

contains

!==========================================================================
! input, reading and initialization
!==========================================================================

subroutine read_pao_input(self)
    class(openmx_pao_model) :: self

    type(json_file) :: json
    logical :: found, found_s

    json = parse_input()

    call json%get('model.openmx_pao.pao_file',self%pao_file,found)
    if (.not. found) stop 'model.openmx_pao.pao_file must be present'

    call json%get('model.openmx_pao.v_type',self%v_type,found)
    if (.not. found) self%v_type = 'full'
    if (self%v_type /= 'full' .and. self%v_type /= 'centres' .and. self%v_type /= 'dHdk') then
        stop 'model.openmx_pao.v_type must be "full", "centres" or "dHdk"'
    endif

    call json%get('model.openmx_pao.projection',self%projection,found)
    if (.not. found) self%projection = 'mulliken'
    if (self%projection /= 'mulliken' .and. self%projection /= 'lowdin') then
        stop 'model.openmx_pao.projection must be "mulliken" or "lowdin"'
    endif

    call json%get('model.openmx_pao.eig_method',self%eig_method,found)
    if (.not. found) self%eig_method = 'canonical'
    if (self%eig_method /= 'canonical' .and. self%eig_method /= 'cholesky') then
        stop 'model.openmx_pao.eig_method must be "canonical" or "cholesky"'
    endif

    call json%get('model.openmx_pao.s_cut',self%s_cut,found_s)
    if (.not. found_s) self%s_cut = -1._dp

    call json%get('model.openmx_pao.fermi',self%fermi,found)
    if (.not. found) self%fermi = huge(1._dp)

end subroutine

subroutine fatal(msg)
    !stop from rank 0 only (other ranks wait in mpi_bcast), so abort all ranks
    character(*), intent(in) :: msg
    integer :: ierr
    write(*,*) 'ERROR: ', msg
    call mpi_abort(mpi_comm_world,1,ierr)
    stop
end subroutine

subroutine read_pao_file(self,Hr,Sr,Yr)
    !--------------------------------------------------------------------------
    !Reads System.pao.bin (little-endian stream). Called on rank 0 only.
    !Hr(r,i,j) spinor H (eV), Sr(r,i,j), Yr(r,i,j,a) (Ang).
    !--------------------------------------------------------------------------
    class(openmx_pao_model) :: self
    complex(dp), allocatable, intent(out) :: Hr(:,:,:)
    real(dp), allocatable, intent(out) :: Sr(:,:,:), Yr(:,:,:,:)

    integer :: u, ios, ir, nf
    character(len=16) :: magic
    integer(4) :: hdr(4)
    integer(4), allocatable :: ibuf(:)
    real(dp) :: dbuf(2)
    integer(8) :: fsize, expected
    complex(dp), allocatable :: hb(:,:)
    real(dp), allocatable :: sb(:,:), yb(:,:,:)

    open(newunit=u,file=self%pao_file,access='stream',form='unformatted', &
        status='old',action='read',iostat=ios)
    if (ios /= 0) then
        write(*,*) 'cannot open ', self%pao_file
        call fatal('openmx_pao: cannot open pao_file')
    endif
    inquire(unit=u,size=fsize)

    read(u) magic
    if (magic /= pao_magic) call fatal('openmx_pao: pao_file is not a LINRES_PAO_V1 file')
    read(u) hdr
    self%n_atoms = hdr(1)
    self%nf = hdr(2)
    self%spin_mode = hdr(3)
    self%n_r = hdr(4)
    nf = self%nf
    if (self%n_atoms < 1 .or. nf < 1 .or. self%n_r < 1) call fatal('openmx_pao: unreasonable header')
    expected = 16_8 + 4_8*4 + 8_8*9 + 8_8*3*self%n_atoms + 8_8*2 + 4_8*4*nf + 4_8*3*self%n_r &
        + int(self%n_r,8)*(16_8*4*nf*nf + 8_8*nf*nf + 8_8*3*nf*nf)
    if (fsize /= expected) then
        write(*,*) 'file size', fsize, 'expected', expected
        call fatal('openmx_pao: pao_file has unexpected size')
    endif

    !latt stored row by row (a1x a1y a1z a2x ...): reading into (3,3) gives columns a_i
    read(u) self%latt_vecs
    allocate(self%pos(3,self%n_atoms))
    read(u) self%pos
    read(u) dbuf
    self%fermi_file = dbuf(1)
    if (self%s_cut < 0._dp) self%s_cut = dbuf(2)
    allocate(ibuf(nf))
    allocate(self%orb_atom(nf), self%orb_l(nf), self%orb_mul(nf), self%orb_m(nf))
    read(u) ibuf; self%orb_atom = ibuf
    read(u) ibuf; self%orb_l = ibuf
    read(u) ibuf; self%orb_mul = ibuf
    read(u) ibuf; self%orb_m = ibuf
    deallocate(ibuf)
    allocate(ibuf(3*self%n_r), self%rpts(3,self%n_r))
    read(u) ibuf
    self%rpts = reshape(ibuf,[3,self%n_r])

    allocate(Hr(self%n_r,2*nf,2*nf), Sr(self%n_r,nf,nf), Yr(self%n_r,nf,nf,3))
    allocate(hb(2*nf,2*nf), sb(nf,nf), yb(nf,nf,3))
    do ir=1,self%n_r
        read(u) hb
        read(u) sb
        read(u) yb
        Hr(ir,:,:) = hb
        Sr(ir,:,:) = sb
        Yr(ir,:,:,:) = yb
    end do
    close(u)

end subroutine

subroutine bcast_all(self,Hr,Sr,Yr)
    class(openmx_pao_model) :: self
    complex(dp), allocatable, intent(inout) :: Hr(:,:,:)
    real(dp), allocatable, intent(inout) :: Sr(:,:,:), Yr(:,:,:,:)

    integer :: ierr, rank, ib(4), nf
    real(dp) :: db(2)

    call mpi_comm_rank(mpi_comm_world,rank,ierr)
    if (rank == 0) then
        ib = [self%n_atoms, self%nf, self%spin_mode, self%n_r]
        db = [self%fermi_file, self%s_cut]
    endif
    call mpi_bcast(ib,4,mpi_integer,0,mpi_comm_world,ierr)
    call mpi_bcast(db,2,mpi_double_precision,0,mpi_comm_world,ierr)
    if (rank /= 0) then
        self%n_atoms = ib(1); self%nf = ib(2); self%spin_mode = ib(3); self%n_r = ib(4)
        self%fermi_file = db(1); self%s_cut = db(2)
        nf = self%nf
        allocate(self%pos(3,self%n_atoms))
        allocate(self%orb_atom(nf), self%orb_l(nf), self%orb_mul(nf), self%orb_m(nf))
        allocate(self%rpts(3,self%n_r))
        allocate(Hr(self%n_r,2*nf,2*nf), Sr(self%n_r,nf,nf), Yr(self%n_r,nf,nf,3))
    endif
    nf = self%nf
    call mpi_bcast(self%latt_vecs,9,mpi_double_precision,0,mpi_comm_world,ierr)
    call mpi_bcast(self%pos,3*self%n_atoms,mpi_double_precision,0,mpi_comm_world,ierr)
    call mpi_bcast(self%orb_atom,nf,mpi_integer,0,mpi_comm_world,ierr)
    call mpi_bcast(self%orb_l,nf,mpi_integer,0,mpi_comm_world,ierr)
    call mpi_bcast(self%orb_mul,nf,mpi_integer,0,mpi_comm_world,ierr)
    call mpi_bcast(self%orb_m,nf,mpi_integer,0,mpi_comm_world,ierr)
    call mpi_bcast(self%rpts,3*self%n_r,mpi_integer,0,mpi_comm_world,ierr)
    call mpi_bcast(Hr,size(Hr),mpi_double_complex,0,mpi_comm_world,ierr)
    call mpi_bcast(Sr,size(Sr),mpi_double_precision,0,mpi_comm_world,ierr)
    call mpi_bcast(Yr,size(Yr),mpi_double_precision,0,mpi_comm_world,ierr)
end subroutine

subroutine init(self)
    !--------------------------------------------------------------------------
    !Reads model.openmx_pao from the json input and initializes the model
    !(init_params).
    !--------------------------------------------------------------------------
    class(openmx_pao_model) :: self
    character(len=:), allocatable :: f, vt, pr, em
    real(dp) :: sc, ef

    call self%read_pao_input()
    !copies: init_params assigns these components
    f = self%pao_file; vt = self%v_type; pr = self%projection; em = self%eig_method
    sc = self%s_cut; ef = self%fermi
    call self%init_params(f,vt,pr,em,sc,ef)
end subroutine

subroutine init_params(self,pao_file,v_type,projection,eig_method,s_cut,fermi,quiet)
    !--------------------------------------------------------------------------
    !Initializes the model from explicit parameters (used by init and by the
    !unit tests): s_cut < 0 means "from the file", fermi = huge(1.0_dp) means
    !"from the file".
    !Reads the pao_file (rank 0, broadcast), shifts the energies
    !(H(R) -> H(R) - E_F S(R) (x) 1), builds the half R-box and the on-site L
    !matrices, and prints a summary.
    !--------------------------------------------------------------------------
    class(openmx_pao_model) :: self
    character(*), intent(in) :: pao_file, v_type, projection, eig_method
    real(dp), intent(in) :: s_cut, fermi
    logical, optional, intent(in) :: quiet

    complex(dp), allocatable :: Hr(:,:,:), Hk(:,:), Sk(:,:)
    real(dp), allocatable :: Sr(:,:,:), Yr(:,:,:,:), w(:)
    integer :: rank, ierr, i, a, nf
    real(dp) :: s_input, s_min0
    logical :: verbose

    call mpi_comm_rank(mpi_comm_world,rank,ierr)
    verbose = .true.
    if (present(quiet)) verbose = .not. quiet

    self%pao_file = pao_file
    self%v_type = v_type
    self%projection = projection
    self%eig_method = eig_method
    self%s_cut = s_cut
    self%fermi = fermi
    s_input = self%s_cut
    if (rank == 0) call self%read_pao_file(Hr,Sr,Yr)
    call bcast_all(self,Hr,Sr,Yr)
    nf = self%nf

    if (s_input < 0._dp .and. self%s_cut <= 0._dp) then
        self%s_cut = 1.0e-10_dp
        if (rank == 0) write(*,*) 'WARNING: s_cut unknown (not in the file, not in the input), using 1e-10'
    endif

    self%n_orb = 2*nf
    self%nonorth = .true.
    self%f_type = -1

    if (self%fermi == huge(1._dp)) self%fermi = self%fermi_file

    allocate(self%tau(3,nf))
    do i=1,nf
        a = self%orb_atom(i)
        if (a < 1 .or. a > self%n_atoms) call fatal('openmx_pao: orb_atom out of range')
        self%tau(:,i) = self%pos(:,a)
    end do

    !H(R) -> H(R) - E_F S(R) (x) 1: generalized eigenvalues shift by -E_F
    do i=1,self%n_r
        Hr(i,1:nf,1:nf) = Hr(i,1:nf,1:nf) - self%fermi * Sr(i,:,:)
        Hr(i,nf+1:,nf+1:) = Hr(i,nf+1:,nf+1:) - self%fermi * Sr(i,:,:)
    end do

    call build_half_box(self,Hr,Sr,Yr)
    deallocate(Hr,Sr,Yr)

    call self%build_lambda()

    if (rank == 0 .and. verbose) then
        !smallest overlap eigenvalue at Gamma
        call create_Sk(self,[0._dp,0._dp,0._dp],Sk,orbital=.true.)
        allocate(w(nf))
        call eig_herm_values(Sk,w)
        s_min0 = w(1)
        write(*,*) 'OpenMX non-orthogonal PAO model'
        write(*,*) '  pao_file:    ', self%pao_file
        write(*,*) '  atoms:       ', self%n_atoms
        write(*,*) '  orbitals:    ', nf, ' (spinor basis size', self%n_orb, ')'
        write(*,*) '  R vectors:   ', self%n_r, ' (', self%n_rh, ' after H(-R)=H(R)^+ )'
        write(*,*) '  spin mode:   ', self%spin_mode
        write(*,*) '  v_type:      ', self%v_type
        write(*,*) '  projection:  ', self%projection
        write(*,*) '  eig_method:  ', self%eig_method
        write(*,*) '  s_cut:       ', self%s_cut
        write(*,*) '  E_F shift:   ', self%fermi, ' eV (file:', self%fermi_file, ')'
        write(*,*) '  min eig S(Gamma):', s_min0
        if (.not. self%have_lambda) write(*,*) '  orbital labels unknown: create_lmat (ohe, oree) not available'
        write(*,*) '  lattice vectors (Ang):'
        do i=1,3
            write(*,'(4X,3F14.8)') self%latt_vecs(:,i)
        end do
        write(*,*) '  atomic positions (Ang):'
        do a=1,self%n_atoms
            write(*,'(4X,I5,3F14.8)') a, self%pos(:,a)
        end do
    endif
    if (allocated(Hk)) deallocate(Hk)

end subroutine

subroutine build_half_box(self,Hr,Sr,Yr)
    !--------------------------------------------------------------------------
    !Keeps R = 0 (weight 1/2) and one R of each (R,-R) pair, using
    !H(-R) = H(R)^+, S(-R) = S(R)^T, Y(-R) = Y(R)^+. Warns if these are violated.
    !--------------------------------------------------------------------------
    class(openmx_pao_model) :: self
    complex(dp), intent(in) :: Hr(:,:,:)
    real(dp), intent(in) :: Sr(:,:,:), Yr(:,:,:,:)

    integer :: i, j, l, nh, rank, ierr, nf, n2, a
    integer, allocatable :: partner(:)
    logical, allocatable :: keep(:)
    real(dp), allocatable :: wgt(:)
    complex(dp), allocatable :: Hh(:,:), Sh(:,:), Yh(:,:)
    integer, allocatable :: rpts_h(:,:)
    real(dp) :: herr, serr, yerr

    call mpi_comm_rank(mpi_comm_world,rank,ierr)
    nf = self%nf
    n2 = 2*nf
    allocate(partner(self%n_r), keep(self%n_r), wgt(self%n_r))
    partner = 0
    do i=1,self%n_r
        do j=1,self%n_r
            if (all(self%rpts(:,j) == -self%rpts(:,i))) then
                partner(i) = j
                exit
            endif
        end do
        if (partner(i) == 0) then
            write(*,*) 'R =', self%rpts(:,i), ' has no -R partner'
            stop 'openmx_pao: the set of R vectors must be closed under R -> -R'
        endif
    end do

    herr = 0._dp; serr = 0._dp; yerr = 0._dp
    do i=1,self%n_r
        if (all(self%rpts(:,i) == 0)) then
            keep(i) = .true.; wgt(i) = 0.5_dp
        else
            keep(i) = (first_nonzero(self%rpts(:,i)) > 0)
            wgt(i) = 1._dp
        endif
        j = partner(i)
        herr = max(herr, maxval(abs(Hr(j,:,:) - transpose(conjg(Hr(i,:,:))))))
        serr = max(serr, maxval(abs(Sr(j,:,:) - transpose(Sr(i,:,:)))))
        do a=1,3
            yerr = max(yerr, maxval(abs(Yr(j,:,:,a) - transpose(Yr(i,:,:,a)))))
        end do
    end do
    if (rank == 0) then
        if (herr > 1e-6_dp) write(*,*) 'WARNING: max |H(-R) - H(R)^+| =', herr, ' eV'
        if (serr > 1e-8_dp) write(*,*) 'WARNING: max |S(-R) - S(R)^T| =', serr
        if (yerr > 1e-8_dp) write(*,*) 'WARNING: max |Y(-R) - Y(R)^+| =', yerr, ' Ang', &
            ' (the converter symmetrizes Y; the result is Hermitised here)'
    endif

    nh = count(keep)
    self%n_rh = nh
    allocate(Hh(nh,n2*n2), Sh(nh,nf*nf), Yh(nh,3*nf*nf), rpts_h(3,nh))
    j = 0
    do i=1,self%n_r
        if (.not. keep(i)) cycle
        j = j + 1
        Hh(j,:) = wgt(i) * reshape(Hr(i,:,:),[n2*n2])
        Sh(j,:) = wgt(i) * reshape(cmplx(Sr(i,:,:),0._dp,dp),[nf*nf])
        Yh(j,:) = wgt(i) * reshape(cmplx(Yr(i,:,:,:),0._dp,dp),[3*nf*nf])
        rpts_h(:,j) = self%rpts(:,i)
    end do
    call self%ftH%init(self%latt_vecs,rpts_h,Hh,1,lower=.false.)
    call self%ftS%init(self%latt_vecs,rpts_h,Sh,1,lower=.false.)
    call self%ftY%init(self%latt_vecs,rpts_h,Yh,3,lower=.false.)

    allocate(self%cH(n2,n2), self%cdH(n2,n2,3), self%cS(nf,nf), self%cdS(nf,nf,3), self%cX(nf,nf,3))
    allocate(self%cd2H(n2,n2,6), self%cd2S(nf,nf,6))
    allocate(self%cU(nf,nf), self%cseig(nf), self%cShalf(nf,nf))
    allocate(self%cP(n2,n2,3), self%cB(n2,n2,3))
    self%c_valid = .false.
    l = 0

contains
    integer function first_nonzero(r)
        integer, intent(in) :: r(3)
        integer :: m
        first_nonzero = 0
        do m=1,3
            if (r(m) /= 0) then
                first_nonzero = sign(1,r(m))
                return
            endif
        end do
    end function
end subroutine

!==========================================================================
! Fourier transforms and the per-k cache
!==========================================================================

subroutine update_cache(self,k,need_d2)
    !--------------------------------------------------------------------------
    !H, dH, S_orb, dS_orb, X_orb (and d2H, d2S_orb if need_d2 or if a
    !curvature was requested before) at k. Reuses the cache for the same k.
    !--------------------------------------------------------------------------
    class(openmx_pao_model) :: self
    real(dp), intent(in) :: k(3)
    logical, intent(in) :: need_d2

    integer :: nf, n2, nder, nc
    complex(dp), allocatable :: res(:,:,:,:)

    if (self%c_valid) then
        if (all(k == self%ck)) then
            if (self%c_d2 .or. .not. need_d2) return
        endif
    endif

    nf = self%nf; n2 = 2*nf
    nder = 1
    if (need_d2 .or. self%want_d2) nder = 2
    nc = merge(10,4,nder == 2)

    allocate(res(n2,n2,1,nc))
    call self%ftH%transform(k,nder,res)
    self%cH = res(:,:,1,1)
    self%cdH = res(:,:,1,2:4)
    if (nder == 2) self%cd2H = res(:,:,1,5:10)
    deallocate(res)
    allocate(res(nf,nf,1,nc))
    call self%ftS%transform(k,nder,res)
    self%cS = res(:,:,1,1)
    self%cdS = res(:,:,1,2:4)
    if (nder == 2) self%cd2S = res(:,:,1,5:10)
    deallocate(res)
    if (self%c_valid) then
        !only the second derivatives were missing
        if (all(k == self%ck)) then
            self%c_d2 = (nder == 2)
            return
        endif
    endif
    if (self%v_type == 'full') then
        allocate(res(nf,nf,3,1))
        call self%ftY%transform(k,0,res)
        self%cX = res(:,:,:,1)
    endif

    self%ck = k
    self%c_valid = .true.
    self%c_d2 = (nder == 2)
    self%c_shalf = .false.
    self%c_eigs = .false.
    self%c_pb = .false.
    self%c_sc = .false.
end subroutine

subroutine create_Sk(self,k,Sk,orbital)
    !--------------------------------------------------------------------------
    !Overlap S(k) in the spinor basis, S_orb (x) 1 (or S_orb if orbital).
    !For diagnostics and tests.
    !--------------------------------------------------------------------------
    class(openmx_pao_model) :: self
    real(dp), intent(in) :: k(3)
    complex(dp), allocatable, intent(out) :: Sk(:,:)
    logical, optional, intent(in) :: orbital

    integer :: nf
    logical :: orb

    orb = .false.
    if (present(orbital)) orb = orbital
    call self%update_cache(k,.false.)
    nf = self%nf
    if (orb) then
        allocate(Sk(nf,nf))
        Sk = self%cS
    else
        allocate(Sk(2*nf,2*nf))
        Sk = (0._dp,0._dp)
        Sk(1:nf,1:nf) = self%cS
        Sk(nf+1:,nf+1:) = self%cS
    endif
end subroutine

subroutine eig_herm_values(A,w)
    !eigenvalues of a Hermitian matrix (A is not modified)
    use lapack95, only: heevr
    complex(dp), intent(in) :: A(:,:)
    real(dp), intent(out) :: w(:)
    complex(dp), allocatable :: B(:,:)
    B = A
    call heevr(B,w,uplo='L')
end subroutine

!==========================================================================
! gen_model interface: eigenproblem, velocity, curvature
!==========================================================================

subroutine diagonalize_pao(self,k,w,evecs,times)
    !--------------------------------------------------------------------------
    !Generalized eigenproblem H C = S C E at k (eV, relative to the Fermi level),
    !see geneigen. Eigenvectors of decoupled (ill-conditioned) states are zero.
    !--------------------------------------------------------------------------
    class(openmx_pao_model) :: self
    real(dp), intent(in) :: k(3)
    real(dp), allocatable, intent(out) :: w(:)
    complex(dp), allocatable, intent(out) :: evecs(:,:)
    real(dp), optional, intent(inout) :: times(10,2)

    integer :: npen, ndec
    real(dp) :: smin
    logical :: fb

    call tic(times,7)
    call self%update_cache(k,.false.)
    call toc(times,7)

    call tic(times,8)
    call geneigen(self%cH,self%cS,self%s_cut,self%eig_method,w,evecs,npen,ndec, &
        s_min=smin,U=self%cU,s=self%cseig,fallback=fb)
    call toc(times,8)

    self%c_shalf = .false.
    self%c_eigs = .true.
    self%c_pb = .false.
    self%c_sc = .false.
    self%n_k_total = self%n_k_total + 1
    if (npen > 0) self%n_k_pen = self%n_k_pen + 1
    if (ndec > 0) self%n_k_dec = self%n_k_dec + 1
    if (fb) self%n_chol_fallback = self%n_chol_fallback + 1
    self%s_min_seen = min(self%s_min_seen,smin)
end subroutine

subroutine velocity_ele_pao(self,k,w,evecs,v_ele)
    !--------------------------------------------------------------------------
    !hbar v^a_nm = P^a_nm - 1/2(E_n+E_m) B^a_nm + i(E_n-E_m) Q^a_nm
    !P = C^+ dH C, B = C^+ dS C, Q = C^+ X C (X from v_type). Units Ang/s.
    !
    !Since P, B and Q are Hermitian this equals K + K^dagger with
    !   K = C^+ [ 1/2 dH C - (1/2 dS + i X) C E ],
    !which needs only one product with C^+ per component.
    !P and B themselves are needed only for the band curvature.
    !--------------------------------------------------------------------------
    class(openmx_pao_model) :: self
    real(dp), intent(in) :: k(3), w(:)
    complex(dp), intent(in) :: evecs(:,:)
    complex(dp), intent(out) :: v_ele(:,:,:)

    integer :: a, n, m, nf, n2, i, j
    complex(dp), allocatable :: CE(:,:), G(:,:), T(:,:), Km(:,:)

    call self%update_cache(k,.false.)
    nf = self%nf; n2 = 2*nf
    allocate(CE(n2,n2), G(nf,nf), T(n2,n2), Km(n2,n2))
    do m=1,n2
        CE(:,m) = evecs(:,m)*w(m)
    end do

    do a=1,3
        select case (self%v_type)
        case ('full')
            G = 0.5_dp*self%cdS(:,:,a) + ii*self%cX(:,:,a)
        case ('centres')
            do j=1,nf
                do i=1,nf
                    G(i,j) = 0.5_dp*self%cdS(i,j,a) &
                        + ii*0.5_dp*(self%tau(a,i)+self%tau(a,j)) * self%cS(i,j)
                end do
            end do
        case default
            G = 0.5_dp*self%cdS(:,:,a)
        end select
        !T = 1/2 dH C - (G (x) 1_spin) C E
        call zgemm('N','N',n2,n2,n2,(0.5_dp,0._dp),self%cdH(1,1,a),n2,evecs,n2,(0._dp,0._dp),T,n2)
        call zgemm('N','N',nf,n2,nf,(-1._dp,0._dp),G,nf,CE(1,1),n2,(1._dp,0._dp),T(1,1),n2)
        call zgemm('N','N',nf,n2,nf,(-1._dp,0._dp),G,nf,CE(nf+1,1),n2,(1._dp,0._dp),T(nf+1,1),n2)
        call zgemm('C','N',n2,n2,n2,(1._dp,0._dp),evecs,n2,T,n2,(0._dp,0._dp),Km,n2)
        do m=1,n2
            do n=1,m-1
                v_ele(n,m,a) = (Km(n,m) + conjg(Km(m,n))) / hbar
                v_ele(m,n,a) = conjg(v_ele(n,m,a))
            end do
            v_ele(m,m,a) = 2._dp*dble(Km(m,m)) / hbar
        end do
    end do
end subroutine

subroutine spin_ele_pao(self,k,evecs,s_ele,atom)
    !--------------------------------------------------------------------------
    !Matrix elements of the spin operator (see create_smat) in the eigenbasis.
    !
    !With SP the orbital matrix of the projection and C_u, C_d the spin blocks
    !of the eigenvectors, M = C_u^+ SP C_d gives
    !   sigma_x = M + M^+,  sigma_y = -i M + (-i M)^+,
    !   sigma_z = C_u^+ SP C_u - C_d^+ SP C_d.
    !For the total spin C_u^+ S C_u + C_d^+ S C_d = 1, so one of the two terms of
    !sigma_z is enough (0 instead of 1 for the zero columns of decoupled states).
    !For a Mulliken projection SP = 1/2 (Pi S + S Pi) and only the rows of C in
    !the projection contribute to the last product.
    !--------------------------------------------------------------------------
    class(openmx_pao_model) :: self
    real(dp), intent(in) :: k(3)
    complex(dp), intent(in) :: evecs(:,:)
    complex(dp), intent(out) :: s_ele(:,:,:)
    integer, optional, intent(in) :: atom

    integer :: nf, n2, i, n, m, at, np
    real(dp), allocatable :: mask(:)
    integer, allocatable :: ind(:)
    complex(dp), allocatable :: Mx(:,:), Mz(:,:), Cp(:,:), Tp(:,:), smat(:,:,:)
    logical :: zero_col
    complex(dp), parameter :: one = (1._dp,0._dp), zero = (0._dp,0._dp)

    at = 0
    if (present(atom)) at = atom
    nf = self%nf; n2 = 2*nf

    if (at /= 0 .and. self%projection /= 'mulliken') then
        call self%create_smat(k,smat,atom)
        do i=1,3
            call mat_ele(smat(:,:,i),evecs,s_ele(:,:,i))
        end do
        return
    endif

    call self%update_cache(k,.false.)
    !S C, kept for the other projections at this k
    if (.not. self%c_sc) then
        if (.not. allocated(self%cSC)) allocate(self%cSC(n2,n2))
        call zgemm('N','N',nf,n2,nf,one,self%cS,nf,evecs(1,1),n2,zero,self%cSC(1,1),n2)
        call zgemm('N','N',nf,n2,nf,one,self%cS,nf,evecs(nf+1,1),n2,zero,self%cSC(nf+1,1),n2)
        self%c_sc = .true.
    endif

    allocate(Mx(n2,n2), Mz(n2,n2))
    if (at == 0) then
        call zgemm('C','N',n2,n2,nf,one,evecs(1,1),n2,self%cSC(nf+1,1),n2,zero,Mx,n2)
        call zgemm('C','N',n2,n2,nf,one,evecs(1,1),n2,self%cSC(1,1),n2,zero,Mz,n2)
        Mz = 2._dp*Mz
        do n=1,n2
            zero_col = all(evecs(:,n) == zero)
            if (.not. zero_col) Mz(n,n) = Mz(n,n) - 1._dp
        end do
        do m=1,n2
            do n=1,n2
                s_ele(n,m,1) = Mx(n,m) + conjg(Mx(m,n))
                s_ele(n,m,2) = -ii*(Mx(n,m) - conjg(Mx(m,n)))
                s_ele(n,m,3) = Mz(n,m)
            end do
        end do
    else
        allocate(mask(nf))
        call self%proj_mask(at,mask)
        ind = pack([(i, i=1,nf)], mask > 0._dp)
        np = size(ind)
        allocate(Cp(np,n2), Tp(np,n2))
        !C_u^+ SP C_d = 1/2 [ (Pi C_u)^+ (S C)_d + (S C)_u^+ (Pi C_d) ]
        Cp = evecs(ind,:); Tp = self%cSC(nf+ind,:)
        call zgemm('C','N',n2,n2,np,(0.5_dp,0._dp),Cp,np,Tp,np,zero,Mx,n2)
        !half of C_u^+ SP C_u; the other half is its Hermitian conjugate
        Tp = self%cSC(ind,:)
        call zgemm('C','N',n2,n2,np,(0.5_dp,0._dp),Cp,np,Tp,np,zero,Mz,n2)
        Cp = evecs(nf+ind,:)
        call zgemm('C','N',n2,n2,np,(0.5_dp,0._dp),Tp,np,Cp,np,one,Mx,n2)
        Tp = self%cSC(nf+ind,:)
        call zgemm('C','N',n2,n2,np,(-0.5_dp,0._dp),Cp,np,Tp,np,one,Mz,n2)
        do m=1,n2
            do n=1,n2
                s_ele(n,m,1) = Mx(n,m) + conjg(Mx(m,n))
                s_ele(n,m,2) = -ii*(Mx(n,m) - conjg(Mx(m,n)))
                s_ele(n,m,3) = Mz(n,m) + conjg(Mz(m,n))
            end do
        end do
    endif
end subroutine

subroutine band_curvature_pao(self,k,w,evecs,v_ele,curv)
    !--------------------------------------------------------------------------
    !curv(n,a,b) = 1/hbar^2 d^2E_n/dk_a dk_b for the generalized eigenproblem:
    !   d_a d_b E_n = [C^+(d_ad_b H - E_n d_ad_b S)C]_nn - d_aE_n B^b_nn - d_bE_n B^a_nn
    !       + sum_{m/=n} 2 Re[conj(Qt^a_mn) Qt^b_mn] / (E_n - E_m)
    !   Qt^a_mn = P^a_mn - E_n B^a_mn,  d_aE_n = Re(P^a_nn - E_n B^a_nn)
    !Degenerate pairs are skipped with the test of the default implementation.
    !--------------------------------------------------------------------------
    class(openmx_pao_model) :: self
    real(dp), intent(in) :: k(3), w(:)
    complex(dp), intent(in) :: evecs(:,:), v_ele(:,:,:)
    real(dp), intent(out) :: curv(:,:,:)

    integer, parameter :: ia(6) = [1,2,3,1,1,2], ib(6) = [1,2,3,2,3,3]
    integer :: nf, n2, l, a, b, n, m
    complex(dp), allocatable :: tmpH(:,:), tmpS(:,:)
    real(dp), allocatable :: dE(:,:), dH2(:), dS2(:)
    real(dp) :: machine_eps, sum2
    complex(dp) :: qa, qb

    self%want_d2 = .true.
    call self%update_cache(k,.true.)
    if (.not. self%c_pb) then
        call recompute_pb(self,evecs)
    endif
    nf = self%nf; n2 = 2*nf
    machine_eps = epsilon(machine_eps)

    allocate(dE(n2,3))
    do a=1,3
        do n=1,n2
            dE(n,a) = dble(self%cP(n,n,a) - w(n)*self%cB(n,n,a))
        end do
    end do

    allocate(tmpH(n2,n2), tmpS(n2,n2), dH2(n2), dS2(n2))
    do l=1,6
        a = ia(l); b = ib(l)
        !diagonals of C^+ d2H C and C^+ (d2S (x) 1) C
        call zgemm('N','N',n2,n2,n2,(1._dp,0._dp),self%cd2H(:,:,l),n2,evecs,n2,(0._dp,0._dp),tmpH,n2)
        call zgemm('N','N',nf,n2,nf,(1._dp,0._dp),self%cd2S(:,:,l),nf,evecs(1,1),n2,(0._dp,0._dp),tmpS(1,1),n2)
        call zgemm('N','N',nf,n2,nf,(1._dp,0._dp),self%cd2S(:,:,l),nf,evecs(nf+1,1),n2,(0._dp,0._dp),tmpS(nf+1,1),n2)
        do n=1,n2
            dH2(n) = dble(dot_product(evecs(:,n),tmpH(:,n)))
            dS2(n) = dble(dot_product(evecs(:,n),tmpS(:,n)))
        end do
        do n=1,n2
            sum2 = 0._dp
            do m=1,n2
                if (m == n) cycle
                if ( abs(w(n)-w(m)) / abs(w(n)+w(m)) > 1000 * machine_eps ) then
                    qa = self%cP(m,n,a) - w(n)*self%cB(m,n,a)
                    qb = self%cP(m,n,b) - w(n)*self%cB(m,n,b)
                    sum2 = sum2 + 2._dp*dble(conjg(qa)*qb) / (w(n)-w(m))
                endif
            end do
            curv(n,a,b) = ( dH2(n) - w(n)*dS2(n) - dE(n,a)*dble(self%cB(n,n,b)) &
                - dE(n,b)*dble(self%cB(n,n,a)) + sum2 ) / hbar**2
            curv(n,b,a) = curv(n,a,b)
        end do
    end do
end subroutine

subroutine recompute_pb(self,evecs)
    class(openmx_pao_model) :: self
    complex(dp), intent(in) :: evecs(:,:)
    integer :: a
    do a=1,3
        call mat_ele(self%cdH(:,:,a),evecs,self%cP(:,:,a))
        call mat_ele_orb(self%cdS(:,:,a),evecs,self%cB(:,:,a))
    end do
    self%c_pb = .true.
end subroutine

subroutine report_pao(self)
    !--------------------------------------------------------------------------
    !End-of-run report (rank 0) of the generalized eigenproblem: k-points with
    !penalized and decoupled overlap directions, Cholesky fallbacks, and the
    !smallest overlap eigenvalue. Collective: all ranks must call it.
    !--------------------------------------------------------------------------
    class(openmx_pao_model) :: self
    integer :: rank, ierr, cnt(4), tot(4)
    real(dp) :: smin

    call mpi_comm_rank(mpi_comm_world,rank,ierr)
    cnt = [self%n_k_total, self%n_k_pen, self%n_k_dec, self%n_chol_fallback]
    call mpi_reduce(cnt,tot,4,mpi_integer,mpi_sum,0,mpi_comm_world,ierr)
    call mpi_reduce(self%s_min_seen,smin,1,mpi_double_precision,mpi_min,0,mpi_comm_world,ierr)
    if (rank == 0 .and. tot(1) > 0) then
        write(*,*) 'openmx_pao generalized eigenproblem statistics:'
        write(*,*) '  k-points diagonalized:                   ', tot(1)
        write(*,*) '  k-points with penalized directions:      ', tot(2), ' (s < s_cut =', self%s_cut, ')'
        write(*,*) '  k-points with decoupled directions:      ', tot(3)
        if (self%eig_method == 'cholesky') &
        write(*,*) '  k-points where Cholesky failed (canonical used):', tot(4)
        write(*,*) '  smallest overlap eigenvalue encountered: ', smin
    endif
end subroutine

!==========================================================================
! operators
!==========================================================================

subroutine create_Hk(self,k,Hk)
    !--------------------------------------------------------------------------
    !H(k) in the non-orthogonal basis (eV, minus E_F S(k)). Its standard
    !eigenvalues are NOT the band energies (use diagonalize); for diagnostics.
    !--------------------------------------------------------------------------
    class(openmx_pao_model) :: self
    real(dp), intent(in) :: k(3)
    complex(dp), allocatable, intent(out) :: Hk(:,:)

    call self%update_cache(k,.false.)
    allocate(Hk(self%n_orb,self%n_orb))
    Hk = self%cH
end subroutine

subroutine create_vk(self,k,vk,ind)
    !--------------------------------------------------------------------------
    !Basis matrix (1/hbar) dH/dk, only meaningful for v_type dHdk with S = 1.
    !The velocity of this model is given by velocity_ele.
    !--------------------------------------------------------------------------
    class(openmx_pao_model) :: self
    real(dp), intent(in) :: k(3)
    complex(dp), allocatable, intent(out) :: vk(:,:,:)
    integer, intent(in), optional :: ind

    if (self%v_type /= 'dHdk') stop 'openmx_pao: use velocity_ele (create_vk only for v_type dHdk)'
    call self%update_cache(k,.false.)
    allocate(vk(self%n_orb,self%n_orb,3))
    vk = self%cdH / hbar
end subroutine

subroutine create_vk_dk(self,k,vk_dk)
    class(openmx_pao_model) :: self
    real(dp), intent(in) :: k(3)
    complex(dp), allocatable, intent(out) :: vk_dk(:,:,:,:)
    stop 'openmx_pao: create_vk_dk is not available (the curvature comes from band_curvature)'
end subroutine

subroutine proj_mask(self,atom,mask)
    !orbital mask (nf) of projection atom (0 or absent: all orbitals)
    class(openmx_pao_model) :: self
    integer, intent(in) :: atom
    real(dp), intent(out) :: mask(:)
    integer :: i, o

    if (atom == 0) then
        mask = 1._dp
        return
    endif
    if (.not. self%projs_defined) stop 'projs must be defined to use projections'
    mask = 0._dp
    do i=1,self%projs%n_orbs(atom)
        o = self%projs%orbs(i,atom)
        if (o > self%nf) o = o - self%nf
        mask(o) = 1._dp
    end do
end subroutine

subroutine ensure_shalf(self)
    class(openmx_pao_model) :: self
    if (self%c_shalf) return
    call sqrt_overlap(self%cU,self%cseig,self%cShalf)
    self%c_shalf = .true.
end subroutine

subroutine create_smat(self,k,smat,atom)
    !--------------------------------------------------------------------------
    !Spin basis matrix sigma^alpha = S_orb(k) (x) sigma_Pauli (no factor 1/2).
    !With atom /= 0, restricted to the orbitals of projection atom:
    !   mulliken: S^P_ij = 1/2 ([i in P] + [j in P]) S_ij
    !   lowdin:   S^P = S^1/2 Pi_P S^1/2
    !Requires diagonalize at the same k for lowdin (eigendecomposition of S).
    !--------------------------------------------------------------------------
    class(openmx_pao_model) :: self
    real(dp), intent(in) :: k(3)
    complex(dp), allocatable, intent(out) :: smat(:,:,:)
    integer, optional, intent(in) :: atom

    integer :: nf, i, j, at
    real(dp), allocatable :: mask(:)
    complex(dp), allocatable :: SP(:,:), tmp(:,:)

    call self%update_cache(k,.false.)
    nf = self%nf
    at = 0
    if (present(atom)) at = atom
    allocate(mask(nf), SP(nf,nf))
    call self%proj_mask(at,mask)

    if (at == 0) then
        SP = self%cS
    elseif (self%projection == 'mulliken') then
        do j=1,nf
            do i=1,nf
                SP(i,j) = 0.5_dp*(mask(i)+mask(j)) * self%cS(i,j)
            end do
        end do
    else
        call ensure_eig_s(self,k)
        call ensure_shalf(self)
        allocate(tmp(nf,nf))
        do j=1,nf
            tmp(:,j) = self%cShalf(:,j) * mask(j)
        end do
        call zgemm('N','N',nf,nf,nf,(1._dp,0._dp),tmp,nf,self%cShalf,nf,(0._dp,0._dp),SP,nf)
    endif

    allocate(smat(2*nf,2*nf,3))
    smat = (0._dp,0._dp)
    !sigma_x
    smat(1:nf,nf+1:,1) = SP
    smat(nf+1:,1:nf,1) = SP
    !sigma_y: <up|sigma_y|down> = -i
    smat(1:nf,nf+1:,2) = -ii*SP
    smat(nf+1:,1:nf,2) = ii*SP
    !sigma_z
    smat(1:nf,1:nf,3) = SP
    smat(nf+1:,nf+1:,3) = -SP
end subroutine

subroutine ensure_eig_s(self,k)
    !eigendecomposition of S_orb(k) in the cache (set by diagonalize; computed
    !here if diagonalize was not called at this k, e.g. with eig_method cholesky
    !it is always available since geneigen returns U and s)
    use lapack95, only: heevr
    class(openmx_pao_model) :: self
    real(dp), intent(in) :: k(3)
    complex(dp), allocatable :: B(:,:)
    if (self%c_eigs) return
    B = self%cS
    call heevr(B,self%cseig,z=self%cU,uplo='L')
    self%c_eigs = .true.
    self%c_shalf = .false.
end subroutine

subroutine create_lmat_pao(self,k,lmat,atom)
    !--------------------------------------------------------------------------
    !Orbital angular momentum basis matrix, atom-centred approximation:
    !   L = S^1/2 Lambda S^1/2 (x) 1_spin
    !Lambda: block-diagonal on-site L of the real harmonics (per atom, l shell
    !and multiplicity). With atom /= 0 only the orbitals of projection atom
    !contribute to Lambda.
    !--------------------------------------------------------------------------
    class(openmx_pao_model) :: self
    real(dp), intent(in) :: k(3)
    complex(dp), allocatable, intent(out) :: lmat(:,:,:)
    integer, optional, intent(in) :: atom

    integer :: nf, a, i, j, at
    real(dp), allocatable :: mask(:)
    complex(dp), allocatable :: Lam(:,:), tmp(:,:), Lk(:,:)

    if (.not. self%have_lambda) stop 'openmx_pao: orbital labels (l, m) unknown, L not available'
    call self%update_cache(k,.false.)
    call ensure_eig_s(self,k)
    call ensure_shalf(self)
    nf = self%nf
    at = 0
    if (present(atom)) at = atom
    allocate(mask(nf), Lam(nf,nf), tmp(nf,nf), Lk(nf,nf))
    call self%proj_mask(at,mask)

    allocate(lmat(2*nf,2*nf,3))
    lmat = (0._dp,0._dp)
    do a=1,3
        do j=1,nf
            do i=1,nf
                Lam(i,j) = mask(i)*mask(j)*self%lambda(i,j,a)
            end do
        end do
        call zgemm('N','N',nf,nf,nf,(1._dp,0._dp),Lam,nf,self%cShalf,nf,(0._dp,0._dp),tmp,nf)
        call zgemm('N','N',nf,nf,nf,(1._dp,0._dp),self%cShalf,nf,tmp,nf,(0._dp,0._dp),Lk,nf)
        lmat(1:nf,1:nf,a) = Lk
        lmat(nf+1:,nf+1:,a) = Lk
    end do
end subroutine

subroutine build_lambda(self)
    !--------------------------------------------------------------------------
    !On-site L matrices Lambda(nf,nf,3) from the orbital labels (atom, l, mul,
    !m): one (2l+1) block of real_harmonic_lmat(l) per (atom, l, mul).
    !--------------------------------------------------------------------------
    class(openmx_pao_model) :: self
    integer :: nf, i, j, l, lmax
    complex(dp), allocatable :: Ll(:,:,:,:)
    logical :: ok

    nf = self%nf
    if (any(self%orb_l < 0)) return
    lmax = maxval(self%orb_l)
    if (lmax > 3) return
    allocate(Ll(7,7,3,0:3))
    Ll = (0._dp,0._dp)
    do l=0,lmax
        call real_harmonic_lmat(l,Ll(1:2*l+1,1:2*l+1,:,l),ok)
        if (.not. ok) stop 'openmx_pao: L matrices of the real harmonics failed the algebra check'
    end do
    allocate(self%lambda(nf,nf,3))
    self%lambda = (0._dp,0._dp)
    do j=1,nf
        do i=1,nf
            if (self%orb_atom(i) /= self%orb_atom(j)) cycle
            if (self%orb_l(i) /= self%orb_l(j) .or. self%orb_mul(i) /= self%orb_mul(j)) cycle
            l = self%orb_l(i)
            self%lambda(i,j,:) = Ll(self%orb_m(i)+1,self%orb_m(j)+1,:,l)
        end do
    end do
    self%have_lambda = .true.
end subroutine

subroutine real_harmonic_lmat(l,Lm,ok)
    !--------------------------------------------------------------------------
    !Matrices <Y_a|L_alpha|Y_b> (hbar = 1) of the real harmonics of OpenMX
    !(AngularF.c / Set_Orbitals_Grid.c), in OpenMX order:
    !   l=1: x, y, z
    !   l=2: 3z^2-r^2, x^2-y^2, xy, xz, yz
    !   l=3: z(5z^2-3r^2), x(5z^2-r^2), y(5z^2-r^2), z(x^2-y^2), xyz,
    !        x(x^2-3y^2), y(3x^2-y^2)
    !with OpenMX's (positive) normalization prefactors. The harmonics are
    !represented as homogeneous polynomials of degree l; L = -i r x grad maps
    !this space onto itself and L Y_b = sum_a Y_a L_ab is solved by least
    !squares in the monomial basis (exact). ok = .false. if the expansion is
    !not exact, L is not Hermitian, [Lx,Ly] /= iLz (cyclic) or
    !L^2 /= l(l+1).
    !--------------------------------------------------------------------------
    integer, intent(in) :: l
    complex(dp), intent(out) :: Lm(:,:,:)       !(2l+1,2l+1,3)
    logical, intent(out) :: ok

    integer :: nm, nh, i, a, b, c, j, alpha, info
    integer, allocatable :: mono(:,:), ipiv(:)
    real(dp), allocatable :: Y(:,:), M(:,:,:), G(:,:), R(:,:), MY(:,:)
    complex(dp), allocatable :: t1(:,:), t2(:,:)
    real(dp) :: err

    nh = 2*l+1
    nm = (l+1)*(l+2)/2
    allocate(mono(3,nm))
    i = 0
    do a=l,0,-1
        do b=l-a,0,-1
            i = i + 1
            mono(:,i) = [a, b, l-a-b]
        end do
    end do

    !harmonics as columns of Y in the monomial basis
    allocate(Y(nm,nh))
    Y = 0._dp
    select case (l)
    case (0)
        call add(1, 0.282094791773878_dp, 0,0,0)
    case (1)
        call add(1, 0.48860251190292_dp, 1,0,0)
        call add(2, 0.48860251190292_dp, 0,1,0)
        call add(3, 0.48860251190292_dp, 0,0,1)
    case (2)
        !0.31539156525252 (3z^2 - r^2) = 0.31539156525252 (2z^2 - x^2 - y^2)
        call add(1, 2*0.31539156525252_dp, 0,0,2)
        call add(1, -0.31539156525252_dp, 2,0,0)
        call add(1, -0.31539156525252_dp, 0,2,0)
        call add(2, 0.54627421529604_dp, 2,0,0)
        call add(2, -0.54627421529604_dp, 0,2,0)
        call add(3, 1.09254843059208_dp, 1,1,0)
        call add(4, 1.09254843059208_dp, 1,0,1)
        call add(5, 1.09254843059208_dp, 0,1,1)
    case (3)
        !0.373176332590116 (5z^3 - 3 z r^2) = c (2z^3 - 3x^2 z - 3y^2 z)
        call add(1, 2*0.373176332590116_dp, 0,0,3)
        call add(1, -3*0.373176332590116_dp, 2,0,1)
        call add(1, -3*0.373176332590116_dp, 0,2,1)
        !0.457045799464466 x(5z^2 - r^2) = c (4xz^2 - x^3 - xy^2)
        call add(2, 4*0.457045799464466_dp, 1,0,2)
        call add(2, -0.457045799464466_dp, 3,0,0)
        call add(2, -0.457045799464466_dp, 1,2,0)
        call add(3, 4*0.457045799464466_dp, 0,1,2)
        call add(3, -0.457045799464466_dp, 2,1,0)
        call add(3, -0.457045799464466_dp, 0,3,0)
        call add(4, 1.44530572132028_dp, 2,0,1)
        call add(4, -1.44530572132028_dp, 0,2,1)
        call add(5, 2.89061144264055_dp, 1,1,1)
        call add(6, 0.590043589926644_dp, 3,0,0)
        call add(6, -3*0.590043589926644_dp, 1,2,0)
        call add(7, 3*0.590043589926644_dp, 2,1,0)
        call add(7, -0.590043589926644_dp, 0,3,0)
    case default
        stop 'real_harmonic_lmat: only l <= 3'
    end select

    !M(:,:,alpha): action of i L_alpha = r x grad on monomials (real)
    !   i Lx = y d_z - z d_y,  i Ly = z d_x - x d_z,  i Lz = x d_y - y d_x
    allocate(M(nm,nm,3))
    M = 0._dp
    do j=1,nm
        a = mono(1,j); b = mono(2,j); c = mono(3,j)
        if (c > 0) call addm(1, j, real(c,dp), a, b+1, c-1)
        if (b > 0) call addm(1, j, -real(b,dp), a, b-1, c+1)
        if (a > 0) call addm(2, j, real(a,dp), a-1, b, c+1)
        if (c > 0) call addm(2, j, -real(c,dp), a+1, b, c-1)
        if (b > 0) call addm(3, j, real(b,dp), a+1, b-1, c)
        if (a > 0) call addm(3, j, -real(a,dp), a-1, b+1, c)
    end do

    !solve Y Lr = M Y (least squares, normal equations), L = -i Lr
    allocate(G(nh,nh), R(nh,nh), MY(nm,nh), ipiv(nh))
    ok = .true.
    do alpha=1,3
        MY = matmul(M(:,:,alpha),Y)
        G = matmul(transpose(Y),Y)
        R = matmul(transpose(Y),MY)
        call dgesv(nh,nh,G,nh,ipiv,R,nh,info)
        if (info /= 0) then
            ok = .false.
            return
        endif
        err = maxval(abs(matmul(Y,R) - MY))
        if (err > 1e-10_dp) ok = .false.
        Lm(:,:,alpha) = -ii*R
    end do

    !checks: Hermiticity, commutators, L^2
    allocate(t1(nh,nh), t2(nh,nh))
    do alpha=1,3
        if (maxval(abs(Lm(:,:,alpha) - transpose(conjg(Lm(:,:,alpha))))) > 1e-10_dp) ok = .false.
    end do
    do alpha=1,3
        a = mod(alpha,3)+1
        b = mod(alpha+1,3)+1
        t1 = matmul(Lm(:,:,alpha),Lm(:,:,a)) - matmul(Lm(:,:,a),Lm(:,:,alpha)) - ii*Lm(:,:,b)
        if (maxval(abs(t1)) > 1e-10_dp) ok = .false.
    end do
    t2 = matmul(Lm(:,:,1),Lm(:,:,1)) + matmul(Lm(:,:,2),Lm(:,:,2)) + matmul(Lm(:,:,3),Lm(:,:,3))
    do i=1,nh
        t2(i,i) = t2(i,i) - l*(l+1)
    end do
    if (maxval(abs(t2)) > 1e-10_dp) ok = .false.

contains
    integer function idx(p,q,r)
        integer, intent(in) :: p,q,r
        integer :: m
        idx = 0
        do m=1,nm
            if (mono(1,m) == p .and. mono(2,m) == q .and. mono(3,m) == r) then
                idx = m
                return
            endif
        end do
        stop 'real_harmonic_lmat: monomial not found'
    end function
    subroutine add(col,coef,p,q,r)
        integer, intent(in) :: col,p,q,r
        real(dp), intent(in) :: coef
        Y(idx(p,q,r),col) = Y(idx(p,q,r),col) + coef
    end subroutine
    subroutine addm(al,col,coef,p,q,r)
        integer, intent(in) :: al,col,p,q,r
        real(dp), intent(in) :: coef
        M(idx(p,q,r),col,al) = M(idx(p,q,r),col,al) + coef
    end subroutine
end subroutine

subroutine def_projs(self,projs)
    !--------------------------------------------------------------------------
    !Defines projections (1-based spinor indices 1..2nf). Every projection must
    !contain both spin copies (i and i+nf) of each of its orbitals.
    !--------------------------------------------------------------------------
    class(openmx_pao_model) :: self
    type(projs_type), intent(in) :: projs

    integer :: a, i, o, p, nf

    nf = self%nf
    do a=1,projs%n_atoms
        do i=1,projs%n_orbs(a)
            o = projs%orbs(i,a)
            if (o < 1 .or. o > 2*nf) stop 'openmx_pao: orbital index in def_projections out of range'
            if (o <= nf) then
                p = o + nf
            else
                p = o - nf
            endif
            if (.not. any(projs%orbs(1:projs%n_orbs(a),a) == p)) then
                write(*,*) 'projection', a, 'orbital', o, 'is missing its spin partner', p
                stop 'openmx_pao: projections must contain both spin components'
            endif
        end do
    end do

    self%projs = projs
    self%projs_defined = .true.
end subroutine

subroutine get_latt_vecs_pao(self,latt_vecs)
    class(openmx_pao_model) :: self
    real(dp) :: latt_vecs(3,3)
    latt_vecs = self%latt_vecs
end subroutine

end module

module input
use constants
use json_module
use iso_fortran_env, only: stdin => input_unit

implicit none
!--------------------------------------------------------------------------
!Contains all the necessary input parameters and subroutine for reading them.
!--------------------------------------------------------------------------


type input_type
    character(len=:), allocatable :: linres
    character(len=:), allocatable :: model
    integer :: nk(3)
    real(dp), allocatable :: gam(:)
    real(dp), allocatable :: Ef(:)
    integer :: n_fors
    integer, allocatable :: formulas(:)
    real(dp) :: eps
    integer :: n_projs
    integer, allocatable :: atoms(:)
    integer :: n_op1
    real(dp) :: T
end type

type projs_type
    integer :: n_atoms
    integer, allocatable :: n_orbs(:)
    integer, allocatable :: orbs(:,:)
end type

type bands_input_type
    integer :: n_kpts
    integer :: n_sym_kpts
    real(dp), allocatable :: sym_kpts(:,:)
    character(1), allocatable :: kpts_names(:)
    logical :: print_Ham
    logical :: plot_3d
end type

contains

function parse_input() result(json)


    type(json_file) :: json

    character(len=32) :: arg

    character(len=32) :: filename
    logical :: found

    integer :: i

    found = .false.
    do i=1,command_argument_count()

        call get_command_argument(i,arg)
        if ( arg == '-i' ) then
            call get_command_argument(i+1,filename)
            found = .true.
        endif

    end do
    if (.not. found) stop 'You must specify input file'

    call json%initialize(comment_char = '#')
    call json%load_file(filename)

end function

subroutine json_get_matrix(json,variable_path,matrix,is_matrix,trans)
    !this mostly taken from https://github.com/jacobwilliams/json-fortran/issues/203
    type(json_file), intent(inout) :: json
    character(len=:), allocatable, intent(in) :: variable_path
    real(dp), allocatable, intent(out) :: matrix(:,:)
    logical, intent(out) :: is_matrix
    logical, intent(in), optional :: trans

    type(json_value),pointer :: matrix_p, child
    type(json_core) :: core
    real(dp), allocatable :: vec(:)
    integer :: i,n_rows,n_cols
    logical :: trans_in

    if (.not. present(trans) ) then
        trans_in = .false.
    else
        trans_in = trans
    endif

    call json%matrix_info(variable_path,is_matrix,n_sets=n_rows,set_size=n_cols)
    if (is_matrix) then
        if (.not. trans_in) then
            allocate(matrix(n_rows,n_cols))
        else
            allocate(matrix(n_cols,n_rows))
        endif
        allocate(vec(n_cols))
        call json%get(variable_path,matrix_p)
        do i=1,n_rows
            call core%get_child(matrix_p,i,child)
            call core%get(child,vec)
            if (.not. trans_in) then
                matrix(i,:) = vec
            else
                matrix(:,i) = vec
            endif
        end do
    end if

end subroutine


subroutine read_input(inp)
    type(input_type), intent(out) :: inp

    type(json_file) :: json
    logical :: found
    integer, allocatable :: nk(:)
    integer :: nk2,n_gammas,i
    real(dp) :: gamma_min,gamma_max,gam
    integer :: nEf
    real(dp) :: de,Ef
    real(dp), allocatable :: Efs(:)
    integer ::  f1
    integer, allocatable :: f1a(:)

    json = parse_input()

    call json%get('calculation.calc',inp%linres,found)
    if (.not. found) inp%linres = 'None'


    call json%get('model.model_type',inp%model,found)
    if (.not. found) inp%model = 'None'

    !read the k-points
    !can take either nk, [nk] or [nk,nk,nk] as input
    call json%get('calculation.nk',nk,found)
    if (.not. found) then
        call json%get('calculation.nk',nk2,found)
        if (.not. found) nk2 = -1
        allocate(nk(1))
        nk = nk2
    endif 
    if ( size(nk) == 3) then
        inp%nk = nk
    else if ( size(nk) == 1 ) then
            inp%nk = (/ nk, nk, nk /)
    else
        stop 'nk must contain exactly 1 or three values'
    endif
    
    !read gammas
    call json%get('calculation.gammas.min',gamma_min,found)
    if (found) then
        call json%get('calculation.gammas.max',gamma_max,found)
        if (.not. found) stop 'When gammas.min is present gammas.max must be present too.'

        call json%get('calculation.gammas.n',n_gammas,found)
        if (.not. found) stop 'When gammas.min is present n_gammas must be present too.'

        if (gamma_min < 0._dp .or. gamma_max < 0._dp) then
            stop 'gammas must be positive'
        end if

        allocate(inp%gam(n_gammas))
        if (n_gammas == 1) then
            inp%gam(1) = gamma_min
        else
            do i=1,n_gammas
                inp%gam(i) = 10._dp ** ( (log10(gamma_max)-log10(gamma_min)) * &
                    (i-1)/(n_gammas-1) + log10(gamma_min))
            end do
        endif
    else
        call json%get('calculation.gammas',gam,found)
        if (found) then
            allocate(inp%gam(1))
            inp%gam = gam
        else
            call json%get('calculation.gammas',inp%gam,found)
        endif
    endif

    !Fermi level
    call json%get('calculation.fermi',Ef,found)
    if (found) then
        allocate(inp%Ef(1))
        inp%Ef(1) = Ef
    else
        call json%get('calculation.fermi',Efs,found)
        if (found) then
            allocate(inp%Ef(size(Efs)))
            inp%Ef = Efs
        else
            call json%get('calculation.fermi.n',nEf,found)
            if (found) then
                call json%get('calculation.fermi.Ef',Ef,found)
                if (.not. found) stop ' If fermi.n is defined then fermi.Ef &
                        must be specified'
                call json%get('calculation.fermi.dE',dE,found)
                if (.not. found) stop ' if Fermi level is not provided as a list of values then fermi.dE &
                        must be specified'
                if ( mod(nEf,2) == 0 ) then
                    nEf = nEf + 1
                end if
                allocate(inp%Ef(nEf))
                if (nEf == 1) then
                    inp%Ef(1) = Ef
                else
                    do i=1,nEf
                        inp%Ef(i) = Ef-dE + (i-1)/dble(nEf-1) * ( 2*dE )
                    end do
                endif
            endif
        endif
    endif
    
    call json%get('calculation.formulas',f1,found)
    if (found) then
        inp%n_fors = 1
        allocate(inp%formulas(1))
        inp%formulas(1) = f1
    else
        call json%get('calculation.formulas',f1a,found)
        if (found) then
            inp%n_fors = size(f1a)
            allocate(inp%formulas(size(f1a)))
            inp%formulas = f1a
        else
            inp%n_fors = 0
        endif
    endif

    call json%get('calculation.projections',inp%atoms,found)
    if (found) then
        inp%n_projs = size(inp%atoms)
    else
        inp%n_projs = 0
    endif

    if (inp%linres == 'cisp') then
        inp%n_op1 = max(1,inp%n_projs)*3
    else if (inp%linres == 'cond') then
        inp%n_op1 = 3
    else if (inp%linres == 'she') then
        inp%n_op1 = 9
    else if (inp%linres == 'cond2') then
        inp%n_op1 = 9
    endif 

    call json%get('calculation.epsilon',inp%eps,found)
    if (.not. found) inp%eps = -1._dp

    call json%get('calculation.temperature',inp%T,found)
    if (.not. found) inp%T = -1._dp

end subroutine

subroutine test_input(inp,mode)
    type(input_type), intent(inout) :: inp
    character(len=:), allocatable, intent(in), optional :: mode
    
    character(len=:), allocatable :: mode2
    integer :: i

    if (.not. present(mode)) mode2 = 'linres'

    !calc
    if ( mode2 == 'linres' ) then
        if ( inp%linres == 'None' ) stop 'Calc must be defined.'
        !if (.not. any((/ 'cond','cisp','she'/) == inp%linres)) then
        if (.not. any( [ character(len=5) ::  'cond','cond2','cisp','she' ] == inp%linres)) then
            stop 'calc must be one of cond, cond2, cisp, she'
        endif
    endif

    !model
    if (mode2 == 'linres' ) then
        if ( inp%model == 'None' ) stop 'Model must be defined.'
        if (.not. any( [ character(len=6) ::  'tb','wann','Rashba','fplo' ] == inp%model)) then
            stop 'model must be one of wann,tb,Rashba,fplo'
        endif
    endif

    !nk
    if (mode2 == 'linres' ) then
        if (inp%nk(1) == -1) stop 'nk must be defined'
        if ( any( inp%nk <= 0 ) ) stop 'nk must be positive'
    endif

    !gammas
    if (mode2 == 'linres' ) then
        if (.not. allocated(inp%gam)) stop 'gammas must be present'
        if ( any(inp%gam < 0)) stop 'gammas must be positive'
    endif
    
    !fermi
    if (mode2 == 'linres' ) then
        if (.not. allocated(inp%Ef)) stop 'fermi must be present'
    endif

    !formulas
    if (mode2 == 'linres' ) then
        if ( inp%n_fors == 0) stop 'You must specify at least one formula'
    endif

    !epsilon and T
    if (mode2 == 'linres' ) then
        if ( any (inp%formulas == 1)) then
            if ( inp%eps == -1._dp ) stop 'Epsilon must be specified if formula 1 is used'
        endif
        if ( any (inp%formulas == 21)) then
            if ( inp%T == -1._dp ) stop 'temperature must be specified if formula 21 is used'
        endif
    endif

    if (mode2 == 'linres' ) then
        if (inp%linres == 'cond2') then
            do i=1,inp%n_fors
                if (.not. inp%formulas(i) == 21 .and. &
                    .not. inp%formulas(i) == 22 .and. &
                    .not. inp%formulas(i) == 23 .and. &
                    .not. inp%formulas(i) == 24 ) then
                        stop 'only formulas 21,22,23,24 can be used in the cond2 mode'
                endif
            enddo
            if (any(inp%formulas == 24) .and. inp%n_fors /= 1) then
                stop 'formula 24 cannot be used together with other formulas'
            endif
        else
            if (any(inp%formulas == 21) .or. &
                any(inp%formulas == 22) .or. &
                any(inp%formulas == 23) .or. &
                any(inp%formulas == 24) ) then
                stop 'formulas 21,22,23,24 can only be used in the cond2 mode'
            endif
        endif
    endif

    !projections
    if (mode2 == 'linres' ) then
        if ( inp%n_projs > 0 .and. ( inp%linres == 'cond' .or. &
                                     inp%linres == 'she' .or. & 
                                     inp%linres == 'cond2') ) then
            write(*,*) 'WARNING: Projections only allowed for cisp.'
            write(*,*) 'WARNING: setting n_projs = 0'
            inp%n_projs = 0
        endif
    endif

end subroutine

subroutine write_input()

    type(json_file) :: json

    json = parse_input()

    call json%print_file()

end subroutine

subroutine read_projs(projs)
    type(projs_type), intent(out) :: projs

    integer :: i
    integer :: max_norb

    type(json_file) :: json
    type(json_core) :: core
    integer :: var_type
    logical :: found
    type(json_value), pointer :: projs_p,child
    integer, allocatable :: orbs(:)

    json = parse_input()

    call json%info('model.def_projections',found,var_type,projs%n_atoms)
    if (.not. found) stop 'def_projections not found'

    call json%get('model.def_projections',projs_p)

    allocate(projs%n_orbs(projs%n_atoms))
    do i=1,projs%n_atoms
        call core%get_child(projs_p,i,child)
        call core%get(child,orbs)
        projs%n_orbs(i) = size(orbs)
    end do
    max_norb = maxval(projs%n_orbs)
    allocate(projs%orbs(max_norb,projs%n_atoms))

    projs%orbs = 0._dp
    do i=1,projs%n_atoms
        call core%get_child(projs_p,i,child)
        call core%get(child,orbs)
        projs%orbs(1:projs%n_orbs(i),i) = orbs
    end do

end subroutine

subroutine read_bands_input(band_inp)

    type(bands_input_type), intent(out) :: band_inp

    type(json_file) :: json
    character(len=:), allocatable :: variable_path
    logical :: found,is_matrix

    json = parse_input()

    call json%get('bands.n_kpts',band_inp%n_kpts,found)
    if (.not. found) stop 'bands.n_kpts input missing'

    call json%get('bands.3d',band_inp%plot_3d,found)
    if (.not. found) band_inp%plot_3d = .false.

    if (.not. band_inp%plot_3d) then
        variable_path = 'bands.kpts'
        call json_get_matrix(json,variable_path,band_inp%sym_kpts,is_matrix,trans=.true.)
        if (.not. is_matrix) stop 'bands.kpts missing or format is wrong'
        if (size(band_inp%sym_kpts,1) /= 3) stop 'wrong shape of the bands.kpts array'
        band_inp%n_sym_kpts = size(band_inp%sym_kpts,2)
    endif

    call json%get('bands.print_hamiltonian',band_inp%print_ham,found)
    if (.not. found) band_inp%print_ham = .false.

end subroutine

subroutine read_structure(latt_vecs)
    !--------------------------------------------------------------------------
    !Reads the lattice vectors from the input file
    !--------------------------------------------------------------------------

    real(dp),intent(out) :: latt_vecs(3,3)

    real(dp), allocatable :: latt_vecs_alloc(:,:)
    type(json_file) :: json
    real(dp) :: latt_scale
    logical :: found, is_matrix
    integer :: rows,cols
    character(len=:), allocatable :: variable_path
    character(len=:), allocatable :: latt_unit

    json = parse_input()

    call json%matrix_info('model.lattice_vectors',is_matrix,n_sets=rows,set_size=cols)
    if (.not. is_matrix) stop 'wrong lattice_vectors input'
    if (rows /= 3 .or. cols /= 3) stop 'wrong lattice_vectors input'

    variable_path = 'model.lattice_vectors'
    call json_get_matrix(json,variable_path,latt_vecs_alloc,is_matrix,trans=.true.)

    latt_vecs = latt_vecs_alloc

    call json%get('model.lattice_scale',latt_scale,found)
    if (found) latt_vecs = latt_scale * latt_vecs
    
    call json%get('model.lattice_unit',latt_unit,found)
    if (found) then
        if (latt_unit == 'a.u.') then
            latt_vecs = latt_vecs * bohr
        elseif (latt_unit /= 'ang') then
            stop 'Unrecognized latt_unit, only "a.u." and "ang" allowed' 
        endif
    endif
end subroutine

end module




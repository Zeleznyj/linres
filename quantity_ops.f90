module quantity_ops
!--------------------------------------------------------------------------
!Polymorphic construction of the first operator (op1) for each response
!quantity. This replaces the large if-else ladder that used to live in
!eval_k's response_k.
!
!  response_quantity (abstract)            build_op1 deferred
!    |- conductivity_quantity              op1 = velocity matrix elements
!    |- vector_quantity (abstract)         vector op -> mat_ele, optional per-projection
!    |    |- cisp_quantity                 spin vector, per atom projection
!    |    |- oree_quantity                 orbital angular-momentum vector
!    |- anticommutator_quantity (abstract) 1/2 {A, v}, shared 3x3 loop
!         |- she_quantity                  A = spin
!         |- ohe_quantity                  A = orbital
!
!Adding a quantity that reuses one of these patterns needs only a registry row
!in quantity_specs + (at most) a tiny concrete type here. Lives after the model
!modules in the build so it may depend on generic_model without a cycle; eval_k
!uses it.
!--------------------------------------------------------------------------
use constants
use input, only: input_type
use generic_model, only: gen_model
use eval_k_helpers, only: op_ele, tic, toc
use funcs, only: rotate_matrix_vector_axis
use quantity_specs, only: get_quantity_spec, quantity_spec_t, spec_n_op12, &
    OP_VELOCITY, OP_SPIN, OP_ORBITAL, OP_ANTICOMM_SV, OP_ANTICOMM_LV
implicit none
private
public :: response_quantity, make_quantity

type, abstract :: response_quantity
    integer :: n_op12 = 3       ! per-projection operator block size (3 or 9)
contains
    procedure(build_op1_i), deferred :: build_op1
end type

type, extends(response_quantity) :: conductivity_quantity
contains
    procedure :: build_op1 => build_cond
end type

type, extends(response_quantity), abstract :: vector_quantity
contains
    procedure :: build_op1 => build_vector
    procedure(vector_ele_i), deferred :: make_vector
    procedure :: per_projection => vq_per_projection_default
end type

type, extends(vector_quantity) :: cisp_quantity
contains
    procedure :: make_vector => make_spin_vector
    procedure :: per_projection => cisp_per_projection
end type

type, extends(vector_quantity) :: oree_quantity
contains
    procedure :: make_vector => make_orbital_vector
end type

type, extends(response_quantity), abstract :: anticommutator_quantity
contains
    procedure :: build_op1 => build_anticommutator
    procedure(op_ele_i), deferred :: make_op
end type

type, extends(anticommutator_quantity) :: she_quantity
contains
    procedure :: make_op => make_op_spin
end type

type, extends(anticommutator_quantity) :: ohe_quantity
contains
    procedure :: make_op => make_op_orbital
end type

abstract interface
    subroutine build_op1_i(self, model, inp, k, evecs, w, vk_ele, op1_ele, times)
        import :: response_quantity, gen_model, input_type, dp
        class(response_quantity), intent(in) :: self
        class(gen_model) :: model
        type(input_type), intent(in) :: inp
        real(dp), intent(in) :: k(3)
        complex(dp), intent(in) :: evecs(:,:), vk_ele(:,:,:)
        real(dp), intent(in) :: w(:)
        complex(dp), intent(out) :: op1_ele(:,:,:)
        real(dp), optional, intent(inout) :: times(10,2)
    end subroutine

    subroutine vector_ele_i(self, model, k, inp, evecs, ele, atom)
        import :: vector_quantity, gen_model, input_type, dp
        class(vector_quantity), intent(in) :: self
        class(gen_model) :: model
        real(dp), intent(in) :: k(3)
        type(input_type), intent(in) :: inp
        complex(dp), intent(in) :: evecs(:,:)
        complex(dp), intent(out) :: ele(:,:,:)
        integer, optional, intent(in) :: atom
    end subroutine

    subroutine op_ele_i(self, model, k, evecs, A_ele)
        import :: anticommutator_quantity, gen_model, dp
        class(anticommutator_quantity), intent(in) :: self
        class(gen_model) :: model
        real(dp), intent(in) :: k(3)
        complex(dp), intent(in) :: evecs(:,:)
        complex(dp), intent(out) :: A_ele(:,:,:)
    end subroutine
end interface

contains

function make_quantity(inp) result(q)
    !factory: maps the quantity registry's op_kind to a concrete type
    type(input_type), intent(in) :: inp
    class(response_quantity), allocatable :: q
    type(quantity_spec_t) :: spec

    spec = get_quantity_spec(inp%linres)
    select case (spec%op_kind)
    case (OP_VELOCITY);    allocate(conductivity_quantity :: q)
    case (OP_SPIN);        allocate(cisp_quantity          :: q)
    case (OP_ORBITAL);     allocate(oree_quantity          :: q)
    case (OP_ANTICOMM_SV); allocate(she_quantity           :: q)
    case (OP_ANTICOMM_LV); allocate(ohe_quantity           :: q)
    case default
        stop 'make_quantity: no operator builder for this quantity'
    end select
    q%n_op12 = spec_n_op12(spec)
end function

!=== conductivity: op1 = velocity matrix elements ========================
subroutine build_cond(self, model, inp, k, evecs, w, vk_ele, op1_ele, times)
    class(conductivity_quantity), intent(in) :: self
    class(gen_model) :: model
    type(input_type), intent(in) :: inp
    real(dp), intent(in) :: k(3)
    complex(dp), intent(in) :: evecs(:,:), vk_ele(:,:,:)
    real(dp), intent(in) :: w(:)
    complex(dp), intent(out) :: op1_ele(:,:,:)
    real(dp), optional, intent(inout) :: times(10,2)

    op1_ele = vk_ele
end subroutine

!=== vector quantities (cisp, oree): vector op -> mat_ele ================
subroutine build_vector(self, model, inp, k, evecs, w, vk_ele, op1_ele, times)
    class(vector_quantity), intent(in) :: self
    class(gen_model) :: model
    type(input_type), intent(in) :: inp
    real(dp), intent(in) :: k(3)
    complex(dp), intent(in) :: evecs(:,:), vk_ele(:,:,:)
    real(dp), intent(in) :: w(:)
    complex(dp), intent(out) :: op1_ele(:,:,:)
    real(dp), optional, intent(inout) :: times(10,2)

    integer :: n, base

    if (self%per_projection()) then
        ! cisp: one spin vector per atom projection, packed into op1_ele
        do n = 1, inp%params%n_projs
            base = (n-1)*3
            call tic(times,3)
            call self%make_vector(model, k, inp, evecs, op1_ele(:,:,base+1:base+3), atom=inp%params%projs(n))
            if (inp%rotate) call rotate_matrix_vector_axis(op1_ele(:,:,base+1:base+3),inp%xaxis,inp%yaxis,inp%zaxis)
            call toc(times,3)
        end do
    else
        ! oree: single orbital vector
        call tic(times,3)
        call self%make_vector(model, k, inp, evecs, op1_ele(:,:,1:3))
        if (inp%rotate) call rotate_matrix_vector_axis(op1_ele(:,:,1:3),inp%xaxis,inp%yaxis,inp%zaxis)
        call toc(times,3)
    end if
end subroutine

logical function vq_per_projection_default(self) result(p)
    class(vector_quantity), intent(in) :: self
    p = .false.
end function

logical function cisp_per_projection(self) result(p)
    class(cisp_quantity), intent(in) :: self
    p = .true.
end function

subroutine make_spin_vector(self, model, k, inp, evecs, ele, atom)
    class(cisp_quantity), intent(in) :: self
    class(gen_model) :: model
    real(dp), intent(in) :: k(3)
    type(input_type), intent(in) :: inp
    complex(dp), intent(in) :: evecs(:,:)
    complex(dp), intent(out) :: ele(:,:,:)
    integer, optional, intent(in) :: atom

    call model%spin_ele(k, evecs, ele, atom)
end subroutine

subroutine make_orbital_vector(self, model, k, inp, evecs, ele, atom)
    class(oree_quantity), intent(in) :: self
    class(gen_model) :: model
    real(dp), intent(in) :: k(3)
    type(input_type), intent(in) :: inp
    complex(dp), intent(in) :: evecs(:,:)
    complex(dp), intent(out) :: ele(:,:,:)
    integer, optional, intent(in) :: atom

    call orbital_ele(model, k, evecs, ele)
end subroutine

subroutine orbital_ele(model, k, evecs, ele)
    !matrix elements of the orbital angular momentum in the eigenbasis
    class(gen_model) :: model
    real(dp), intent(in) :: k(3)
    complex(dp), intent(in) :: evecs(:,:)
    complex(dp), intent(out) :: ele(:,:,:)

    complex(dp), allocatable :: lmat(:,:,:)
    integer :: i

    call model%create_lmat(k, lmat)
    do i = 1, 3
        call op_ele(lmat(:,:,i), evecs, ele(:,:,i))
    end do
end subroutine

!=== anticommutator quantities (she, ohe): 1/2 {A, v} ====================
subroutine build_anticommutator(self, model, inp, k, evecs, w, vk_ele, op1_ele, times)
    class(anticommutator_quantity), intent(in) :: self
    class(gen_model) :: model
    type(input_type), intent(in) :: inp
    real(dp), intent(in) :: k(3)
    complex(dp), intent(in) :: evecs(:,:), vk_ele(:,:,:)
    real(dp), intent(in) :: w(:)
    complex(dp), intent(out) :: op1_ele(:,:,:)
    real(dp), optional, intent(inout) :: times(10,2)

    complex(dp), allocatable :: A_ele(:,:,:), AV(:,:,:,:)
    integer :: i, j, n, m, n_wann

    n_wann = size(evecs,2)
    allocate(A_ele(n_wann,n_wann,3), AV(n_wann,3,n_wann,3))

    call tic(times,3)
    call self%make_op(model, k, evecs, A_ele)
    if (inp%rotate) call rotate_matrix_vector_axis(A_ele,inp%xaxis,inp%yaxis,inp%zaxis)
    call toc(times,3)

    call tic(times,4)
    !1/2 of the anticommutator of A_i and v_j, formed from the eigenbasis matrices:
    !(AB)_nm = sum_l A_nl B_lm. This needs no basis products (which would require
    !S^-1 in a non-orthogonal basis).
    !A and v are Hermitian, so v A = (A v)^dagger and all nine products A_i v_j are
    !the blocks of a single one, [A_1 A_2 A_3]^dagger [v_1 v_2 v_3].
    call zgemm('C','N',3*n_wann,3*n_wann,n_wann,(1._dp,0._dp),A_ele,n_wann,vk_ele,n_wann, &
        (0._dp,0._dp),AV,3*n_wann)
    do j = 1, 3
        do i = 1, 3
            do m = 1, n_wann
                do n = 1, m
                    op1_ele(n,m,3*(j-1)+i) = 0.5_dp * (AV(n,i,m,j) + conjg(AV(m,i,n,j)))
                    op1_ele(m,n,3*(j-1)+i) = conjg(op1_ele(n,m,3*(j-1)+i))
                end do
            end do
        end do
    end do
    call toc(times,4)
end subroutine

subroutine make_op_spin(self, model, k, evecs, A_ele)
    class(she_quantity), intent(in) :: self
    class(gen_model) :: model
    real(dp), intent(in) :: k(3)
    complex(dp), intent(in) :: evecs(:,:)
    complex(dp), intent(out) :: A_ele(:,:,:)

    call model%spin_ele(k, evecs, A_ele)
end subroutine

subroutine make_op_orbital(self, model, k, evecs, A_ele)
    class(ohe_quantity), intent(in) :: self
    class(gen_model) :: model
    real(dp), intent(in) :: k(3)
    complex(dp), intent(in) :: evecs(:,:)
    complex(dp), intent(out) :: A_ele(:,:,:)

    call orbital_ele(model, k, evecs, A_ele)
end subroutine

end module

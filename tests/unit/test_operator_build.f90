program test_operator_build
!--------------------------------------------------------------------------
!quantity_ops build_op1 against the mock model. With velocity = spin = orbital
!= Pauli matrices, the operator construction has analytic results:
!  cond : op1 == velocity matrix elements
!  she/ohe : 1/2{sigma_i,sigma_j} = delta_ij I  ->  op1 diagonal blocks = I
!  cisp : projection blocks are packed at (n-1)*3+i
!--------------------------------------------------------------------------
use constants, only: dp
use test_utils
use input, only: input_type
use generic_model, only: gen_model
use mock_model_mod, only: mock_model
use eval_k_helpers, only: eigen, mat_ele
use quantity_ops, only: response_quantity, make_quantity
implicit none

class(gen_model), allocatable :: model
type(input_type) :: inp
class(response_quantity), allocatable :: quant
real(dp) :: k(3)
complex(dp), allocatable :: Hk(:,:), vk(:,:,:), vk_ele(:,:,:), op1_ele(:,:,:)
real(dp), allocatable :: w(:)
complex(dp) :: op3(2,2,3)
integer :: i, j, idx

call init_tests('quantity_ops build_op1 (mock model)')

allocate(mock_model :: model)
call model%init()
k = [0.1_dp, 0.2_dp, 0.3_dp]

! eigenvectors, velocity matrix elements (as response_k does)
call model%diagonalize(k, w, Hk)
allocate(vk_ele(2,2,3))
call model%velocity_ele(k, w, Hk, vk_ele)
call model%create_vk(k, vk)
do i = 1, 3
    call mat_ele(vk(:,:,i), Hk, op3(:,:,i))
    call assert_close_arr_c(vk_ele(:,:,i), op3(:,:,i), 'default velocity_ele == mat_ele(create_vk)')
end do

inp%rotate = .false.

!=========== cond: op1 = vk_ele ===========
inp%linres = 'cond'
quant = make_quantity(inp)
call assert_eq_int(quant%n_op12, 3, 'cond n_op12 = 3')
allocate(op1_ele(2,2,3))
call quant%build_op1(model, inp, k, Hk, w, vk_ele, op1_ele)
call assert_close_c(op1_ele(1,2,1), vk_ele(1,2,1), 'cond op1 == vk_ele (comp x)', rtol=1.0e-13_dp)
call assert_close_c(op1_ele(2,1,3), vk_ele(2,1,3), 'cond op1 == vk_ele (comp z)', rtol=1.0e-13_dp)
deallocate(op1_ele)

!=========== she: 1/2{s_i,v_j} with s=v=sigma -> delta_ij * I ===========
inp%linres = 'she'
quant = make_quantity(inp)
call assert_eq_int(quant%n_op12, 9, 'she n_op12 = 9')
allocate(op1_ele(2,2,9))
call quant%build_op1(model, inp, k, Hk, w, vk_ele, op1_ele)
do i = 1, 3
    do j = 1, 3
        idx = 3*(j-1)+i
        if (i == j) then
            call assert_close_c(op1_ele(1,1,idx), (1.0_dp,0.0_dp), 'she diag block = I (1,1)', atol=1.0e-12_dp)
            call assert_close_c(op1_ele(2,2,idx), (1.0_dp,0.0_dp), 'she diag block = I (2,2)', atol=1.0e-12_dp)
            call assert_close_c(op1_ele(1,2,idx), (0.0_dp,0.0_dp), 'she diag block offdiag = 0', atol=1.0e-12_dp)
        else
            call assert_close_c(op1_ele(1,1,idx), (0.0_dp,0.0_dp), 'she i/=j block = 0 (1,1)', atol=1.0e-12_dp)
            call assert_close_c(op1_ele(2,2,idx), (0.0_dp,0.0_dp), 'she i/=j block = 0 (2,2)', atol=1.0e-12_dp)
        end if
    end do
end do
deallocate(op1_ele)

!=========== ohe: same anticommutator path with l = sigma ===========
inp%linres = 'ohe'
quant = make_quantity(inp)
allocate(op1_ele(2,2,9))
call quant%build_op1(model, inp, k, Hk, w, vk_ele, op1_ele)
call assert_close_c(op1_ele(1,1,1), (1.0_dp,0.0_dp), 'ohe (i=j=1) block = I', atol=1.0e-12_dp)
call assert_close_c(op1_ele(1,1,2), (0.0_dp,0.0_dp), 'ohe (i=2,j=1) block = 0', atol=1.0e-12_dp)
deallocate(op1_ele)

!=========== cisp: per-projection packing at (n-1)*3+i ===========
inp%linres = 'cisp'
call inp%params%init([1], [0.0_dp], [0.1_dp], projs=[1,2])
quant = make_quantity(inp)
allocate(op1_ele(2,2,6))
call quant%build_op1(model, inp, k, Hk, w, vk_ele, op1_ele)
do i = 1, 3
    ! mock smat = sigma = vk, so each projection block equals vk_ele
    call assert_close_c(op1_ele(1,2,i),     vk_ele(1,2,i), 'cisp projection 1 block == vk_ele', rtol=1.0e-12_dp)
    call assert_close_c(op1_ele(1,2,3+i),   vk_ele(1,2,i), 'cisp projection 2 block == vk_ele', rtol=1.0e-12_dp)
end do
deallocate(op1_ele)

call finish_tests()
end program

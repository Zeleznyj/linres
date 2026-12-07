program test_pipeline
!--------------------------------------------------------------------------
!The model-agnostic pipeline (gen_model diagonalize / velocity_ele /
!band_curvature and the eigenbasis anticommutator in quantity_ops) against the
!formulas it replaced, on the 3-band mock with non-commuting operators:
!  - she/ohe: 1/2 {A,v} from eigenbasis products == mat_ele of the basis
!    product (the pre-refactor construction)
!  - default band_curvature == the old formula-22 bracket built from
!    mat_ele(create_vk_dk), and == finite differences of the eigenvalues
!  - rotate_band_tensor == rotating vk_dk on both indices (old rotation path)
!--------------------------------------------------------------------------
use constants, only: dp
use test_utils
use input, only: input_type
use generic_model, only: gen_model
use mock_model_mod, only: mock3_model
use eval_k_helpers, only: eigen, mat_ele
use funcs, only: rotate_matrix_vector_axis, rotate_band_tensor
use quantity_ops, only: response_quantity, make_quantity
implicit none

class(gen_model), allocatable :: model
type(input_type) :: inp
class(response_quantity), allocatable :: quant
real(dp) :: k(3), dk(3), h, machine_eps
complex(dp), allocatable :: evecs(:,:), vk(:,:,:), A(:,:,:), vk_dk(:,:,:,:)
complex(dp), allocatable :: v_ele(:,:,:), op1_ele(:,:,:), op_old(:,:,:), avmat(:,:), vdk_ele(:,:)
real(dp), allocatable :: w(:), wp(:), wm(:), wpp(:), wpm(:), wmp(:), wmm(:)
real(dp), allocatable :: curv(:,:,:), curv_old(:,:,:), curv_fd(:,:,:)
real(dp) :: xaxis(3), yaxis(3), zaxis(3)
complex(dp), allocatable :: ev_tmp(:,:)
integer :: i, j, l, n, m, iq
character(len=3) :: qname(2) = ['she', 'ohe']

call init_tests('pipeline: eigenbasis anticommutator and band curvature (mock3)')

allocate(mock3_model :: model)
call model%init()
k = [0.13_dp, -0.21_dp, 0.37_dp]
machine_eps = epsilon(machine_eps)

call model%diagonalize(k, w, evecs)
allocate(v_ele(3,3,3))
call model%velocity_ele(k, w, evecs, v_ele)
call model%create_vk(k, vk)
inp%rotate = .false.

!=========== she / ohe: eigenbasis anticommutator == basis product ===========
allocate(avmat(3,3), op_old(3,3,9), op1_ele(3,3,9))
do iq = 1, 2
    inp%linres = qname(iq)
    quant = make_quantity(inp)
    call quant%build_op1(model, inp, k, evecs, w, v_ele, op1_ele)
    if (iq == 1) then
        call model%create_smat(k, A)
    else
        call model%create_lmat(k, A)
    end if
    do i = 1, 3
        do j = 1, 3
            avmat = 0.5_dp*(matmul(A(:,:,i), vk(:,:,j)) + matmul(vk(:,:,j), A(:,:,i)))
            call mat_ele(avmat, evecs, op_old(:,:,3*(j-1)+i))
        end do
    end do
    do i = 1, 9
        call assert_close_arr_c(op1_ele(:,:,i), op_old(:,:,i), &
            trim(qname(iq))//': eigenbasis 1/2{A,v} == mat_ele(basis product)', rtol=1.0e-12_dp)
    end do
    ! the test is only meaningful if A and v do not commute
    call assert_true(maxval(abs(matmul(A(:,:,1),vk(:,:,2)) - matmul(vk(:,:,2),A(:,:,1)))) > 0.1_dp, &
        trim(qname(iq))//': fixture A and v do not commute')
end do

!=========== default band_curvature == old formula-22 bracket ===========
allocate(curv(3,3,3), curv_old(3,3,3), curv_fd(3,3,3), vdk_ele(3,3))
call model%band_curvature(k, w, evecs, v_ele, curv)
call model%create_vk_dk(k, vk_dk)
do j = 1, 3
    do l = 1, 3
        call mat_ele(vk_dk(:,:,j,l), evecs, vdk_ele)
        do n = 1, 3
            curv_old(n,j,l) = dble(vdk_ele(n,n))
            do m = 1, 3
                if (n /= m .and. abs(w(n)-w(m))/abs(w(n)+w(m)) > 1000*machine_eps) then
                    curv_old(n,j,l) = curv_old(n,j,l) + 2*dble(v_ele(n,m,j)*v_ele(m,n,l))/(w(n)-w(m))
                end if
            end do
        end do
    end do
end do
call assert_close_arr(reshape(curv,[27]), reshape(curv_old,[27]), 'band_curvature == old bracket', &
    rtol=1.0e-13_dp, atol=1.0e-13_dp)

!=========== band_curvature == finite differences of eigenvalues ===========
! mock3: vk = dH/dk, vk_dk = d^2H/dk^2 (no hbar) -> curv = d^2E/dk^2
h = 1.0e-4_dp
do j = 1, 3
    do l = 1, 3
        dk = 0; dk(j) = h
        if (j == l) then
            call model%diagonalize(k+dk, wp, ev_tmp)
            call model%diagonalize(k-dk, wm, ev_tmp)
            curv_fd(:,j,l) = (wp - 2*w + wm)/h**2
        else
            call model%diagonalize(k+h*unit(j)+h*unit(l), wpp, ev_tmp)
            call model%diagonalize(k+h*unit(j)-h*unit(l), wpm, ev_tmp)
            call model%diagonalize(k-h*unit(j)+h*unit(l), wmp, ev_tmp)
            call model%diagonalize(k-h*unit(j)-h*unit(l), wmm, ev_tmp)
            curv_fd(:,j,l) = (wpp - wpm - wmp + wmm)/(4*h**2)
        end if
    end do
end do
call assert_close_arr(reshape(curv,[27]), reshape(curv_fd,[27]), 'band_curvature == finite differences', &
    rtol=1.0e-5_dp, atol=1.0e-5_dp)
call assert_close_arr(reshape(curv,[27]), reshape(reshape(curv,[3,3,3],order=[1,3,2]),[27]), &
    'band_curvature symmetric in (j,l)', rtol=1.0e-12_dp, atol=1.0e-12_dp)

!=========== rotate_band_tensor == old rotation of vk_dk on both indices ===========
xaxis = [cos(0.4_dp), sin(0.4_dp), 0.0_dp]
yaxis = [-sin(0.4_dp)*cos(0.3_dp), cos(0.4_dp)*cos(0.3_dp), sin(0.3_dp)]
zaxis = [sin(0.4_dp)*sin(0.3_dp), -cos(0.4_dp)*sin(0.3_dp), cos(0.3_dp)]
! rotate the first Cartesian index for every second index, then the second.
! (The pre-refactor eval_k interleaved the two passes in one loop, which is not
! a tensor rotation; it was flagged 'not tested'.)
do i = 1, 3
    call rotate_matrix_vector_axis(vk_dk(:,:,:,i), xaxis, yaxis, zaxis)
end do
do i = 1, 3
    call rotate_matrix_vector_axis(vk_dk(:,:,i,:), xaxis, yaxis, zaxis)
end do
call rotate_matrix_vector_axis(v_ele, xaxis, yaxis, zaxis)
do j = 1, 3
    do l = 1, 3
        call mat_ele(vk_dk(:,:,j,l), evecs, vdk_ele)
        do n = 1, 3
            curv_old(n,j,l) = dble(vdk_ele(n,n))
            do m = 1, 3
                if (n /= m .and. abs(w(n)-w(m))/abs(w(n)+w(m)) > 1000*machine_eps) then
                    curv_old(n,j,l) = curv_old(n,j,l) + 2*dble(v_ele(n,m,j)*v_ele(m,n,l))/(w(n)-w(m))
                end if
            end do
        end do
    end do
end do
call rotate_band_tensor(curv, xaxis, yaxis, zaxis)
call assert_close_arr(reshape(curv,[27]), reshape(curv_old,[27]), 'rotate_band_tensor == rotated vk_dk path', &
    rtol=1.0e-12_dp, atol=1.0e-12_dp)

call finish_tests()

contains

function unit(a) result(e)
    integer, intent(in) :: a
    real(dp) :: e(3)
    e = 0; e(a) = 1
end function

end program

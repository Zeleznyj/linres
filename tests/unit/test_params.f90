program test_params
!--------------------------------------------------------------------------
!params_type packs (formula, Ef, gamma, projection, omega) into a 1-D index.
!eval_k relies on get / get_r being exact inverses, so verify the round trips
!and the ordering contract (formula outermost, omega innermost).
!
!Note: params%init allocates params_list once, so each combo uses a fresh
!local params_type (init is not meant to be called twice on the same object).
!--------------------------------------------------------------------------
use constants, only: dp
use test_utils
use input, only: params_type
implicit none

type(params_type) :: p
integer :: par(5)

call init_tests('params get / get_r round-trip')

call check_combo('combo1 (3,3,2,1,1)', [1,2,3], [-0.5_dp,-1.0_dp,-1.5_dp], [0.1_dp,0.5_dp])
call check_combo('combo2 (1,1,3,2,3)', [1], [0.0_dp], [0.1_dp,0.2_dp,0.3_dp], &
                 projs=[1,2], omegas=[0.5_dp,1.0_dp,1.5_dp])
call check_combo('combo3 (1,1,1,1,1)', [11], [0.0_dp], [0.1_dp])
call check_combo('combo4 (2,2,2,2,2)', [1,3], [0.0_dp,0.1_dp], [0.1_dp,0.2_dp], &
                 projs=[1,2], omegas=[0.5_dp,1.0_dp])

!--- ordering contract: formula outermost, omega innermost ---
call p%init([1,3], [0.0_dp], [0.1_dp], omegas=[0.5_dp,1.0_dp])
! sizes (2,1,1,1,2): get(1)=[1,1,1,1,1], get(2)=[1,1,1,1,2], get(3)=[2,1,1,1,1]
par = p%get(1); call assert_true(all(par == [1,1,1,1,1]), 'order get(1)')
par = p%get(2); call assert_true(all(par == [1,1,1,1,2]), 'order get(2) (omega innermost)')
par = p%get(3); call assert_true(all(par == [2,1,1,1,1]), 'order get(3) (formula outermost)')

call finish_tests()

contains

subroutine check_combo(name, formulas, Efs, gammas, projs, omegas)
    character(len=*), intent(in) :: name
    integer, intent(in) :: formulas(:)
    real(dp), intent(in) :: Efs(:), gammas(:)
    integer, intent(in), optional :: projs(:)
    real(dp), intent(in), optional :: omegas(:)

    type(params_type) :: pp        ! fresh each call
    integer :: l, q(5), back(5)
    integer :: i1,i2,i3,i4,i5
    logical :: ok_fwd, ok_inv

    if (present(projs) .and. present(omegas)) then
        call pp%init(formulas, Efs, gammas, projs=projs, omegas=omegas)
    else if (present(projs)) then
        call pp%init(formulas, Efs, gammas, projs=projs)
    else if (present(omegas)) then
        call pp%init(formulas, Efs, gammas, omegas=omegas)
    else
        call pp%init(formulas, Efs, gammas)
    end if

    ok_fwd = .true.
    do l = 1, pp%n_params
        q = pp%get(l)
        if (pp%get_r(q) /= l) ok_fwd = .false.
    end do
    call assert_true(ok_fwd, name//': get_r(get(l)) == l for all l')

    ok_inv = .true.
    do i1=1,pp%n_formulas; do i2=1,pp%n_Efs; do i3=1,pp%n_gammas
      do i4=1,pp%n_projs; do i5=1,pp%n_omegas
        back = pp%get(pp%get_r([i1,i2,i3,i4,i5]))
        if (.not. all(back == [i1,i2,i3,i4,i5])) ok_inv = .false.
      end do; end do; end do; end do; end do
    call assert_true(ok_inv, name//': get(get_r(p)) == p for all tuples')
end subroutine

end program

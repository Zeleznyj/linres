module test_utils
!--------------------------------------------------------------------------
!Minimal zero-dependency unit-test harness. Module-level pass/fail counters;
!finish_tests() prints a summary and `error stop 1` on any failure so the
!shell/CI sees a nonzero exit. Tolerances are explicit; the kernel benchmarks
!carry tiny physical-constant prefactors, so pass rtol and (often) atol=0.
!--------------------------------------------------------------------------
use constants, only: dp
implicit none
private
public :: init_tests, finish_tests
public :: assert_true, assert_eq_int, assert_close, assert_close_c, assert_close_arr
public :: assert_close_arr_c, max_abs_diff_c

integer :: n_pass = 0
integer :: n_fail = 0

contains

subroutine init_tests(name)
    character(len=*), intent(in) :: name
    n_pass = 0; n_fail = 0
    write(*,'(a)') '== '//trim(name)//' =='
end subroutine

subroutine record(ok, msg)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: msg
    if (ok) then
        n_pass = n_pass + 1
    else
        n_fail = n_fail + 1
        write(*,'(a)') '  FAIL: '//trim(msg)
    end if
end subroutine

subroutine assert_true(cond, msg)
    logical, intent(in) :: cond
    character(len=*), intent(in) :: msg
    call record(cond, msg)
end subroutine

subroutine assert_eq_int(got, want, msg)
    integer, intent(in) :: got, want
    character(len=*), intent(in) :: msg
    call record(got == want, msg)
    if (got /= want) write(*,'(a,i0,a,i0)') '    got=', got, ' want=', want
end subroutine

subroutine assert_close(got, want, msg, rtol, atol)
    real(dp), intent(in) :: got, want
    character(len=*), intent(in) :: msg
    real(dp), intent(in), optional :: rtol, atol
    real(dp) :: rt, at, tol
    rt = 1.0e-9_dp;  if (present(rtol)) rt = rtol
    at = 1.0e-12_dp; if (present(atol)) at = atol
    tol = at + rt*abs(want)
    call record(abs(got-want) <= tol, msg)
    if (abs(got-want) > tol) &
        write(*,'(a,es22.14,a,es22.14,a,es10.2)') '    got=', got, ' want=', want, ' |d|=', abs(got-want)
end subroutine

subroutine assert_close_c(got, want, msg, rtol, atol)
    complex(dp), intent(in) :: got, want
    character(len=*), intent(in) :: msg
    real(dp), intent(in), optional :: rtol, atol
    real(dp) :: rt, at, tol
    rt = 1.0e-9_dp;  if (present(rtol)) rt = rtol
    at = 1.0e-12_dp; if (present(atol)) at = atol
    tol = at + rt*abs(want)
    call record(abs(got-want) <= tol, msg)
    if (abs(got-want) > tol) &
        write(*,'(a,2es16.7,a,2es16.7)') '    got=', got, ' want=', want
end subroutine

subroutine assert_close_arr(got, want, msg, rtol, atol)
    real(dp), intent(in) :: got(:), want(:)
    character(len=*), intent(in) :: msg
    real(dp), intent(in), optional :: rtol, atol
    real(dp) :: rt, at
    logical :: ok
    integer :: i
    rt = 1.0e-9_dp;  if (present(rtol)) rt = rtol
    at = 1.0e-12_dp; if (present(atol)) at = atol
    ok = (size(got) == size(want))
    if (ok) then
        do i = 1, size(got)
            if (abs(got(i)-want(i)) > at + rt*abs(want(i))) ok = .false.
        end do
    end if
    call record(ok, msg)
end subroutine

real(dp) function max_abs_diff_c(got, want) result(d)
    !max |got - want| over all elements of two complex matrices
    complex(dp), intent(in) :: got(:,:), want(:,:)
    d = maxval(abs(got - want))
end function

subroutine assert_close_arr_c(got, want, msg, rtol, atol)
    !matrix comparison: max|got-want| <= atol + rtol*max|want|
    complex(dp), intent(in) :: got(:,:), want(:,:)
    character(len=*), intent(in) :: msg
    real(dp), intent(in), optional :: rtol, atol
    real(dp) :: rt, at, d, tol
    rt = 1.0e-12_dp; if (present(rtol)) rt = rtol
    at = 1.0e-12_dp; if (present(atol)) at = atol
    if (any(shape(got) /= shape(want))) then
        call record(.false., msg)
        return
    end if
    d = maxval(abs(got - want))
    tol = at + rt*maxval(abs(want))
    call record(d <= tol, msg)
    if (d > tol) write(*,'(a,es12.4,a,es12.4)') '    max|diff|=', d, ' tol=', tol
end subroutine

subroutine finish_tests()
    write(*,'(a,i0,a,i0,a)') '  result: ', n_pass, ' passed, ', n_fail, ' failed'
    if (n_fail > 0) error stop 1
end subroutine

end module

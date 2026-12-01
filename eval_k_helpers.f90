module eval_k_helpers
!--------------------------------------------------------------------------
!Low-level linear-algebra + timing helpers used by eval_k and quantity_ops.
!
!Extracted from eval_k so that quantity_ops (which needs mat_ele) can be
!compiled BEFORE eval_k without a circular dependency. eval_k re-exports
!eigen and mat_ele, so existing callers (response, k_resolved, bands,
!mag_moms) that `use eval_k, only: eigen, mat_ele` are unaffected.
!--------------------------------------------------------------------------
use lapack95
use mpi
use constants
implicit none
private
public :: eigen, mat_ele, tic, toc

contains

subroutine eigen(A,w)
    !--------------------------------------------------------------------------
    !Finds eigenvalues and eigenvectors of a Hermitian matrix A.
    !
    !Note:!!! Tha matrix A is overwritten!!!
    !
    !Args:
    !   A(complex(:,:)): the matrix - assumes the lower diagonal part
    !
    !Returns:
    !   A: eigenvectors - stored as the columns of A
    !   w: eigenvalues
    !--------------------------------------------------------------------------

    complex(dp),intent(inout) :: A(:,:)
    real(dp), intent(out), allocatable :: w(:)

    integer :: n
    complex(dp), allocatable :: z(:,:)

    n = size(A,1)
    allocate(w(n))
    allocate(z(n,n))

    !call heevd(A,w,'V','L')
    call heevr(A,w,z=z,uplo='L')
    A=z

end subroutine

subroutine mat_ele(mat,evecs,ele)
    !--------------------------------------------------------------------------
    !Calculates matrix elements of operator
    !
    !Args:
    !   mat: matrix of the operator
    !Returns:
    !   evecs: Matrix, which contains the eigenvectors in a row form, i.e., the
    !       rows of evecs are the eigenvectors.
    !
    !Note: Requires BLAS.
    !--------------------------------------------------------------------------

    complex(dp), intent(in) :: mat(:,:)
    complex(dp), intent(in) :: evecs(:,:)
    complex(dp), intent(out) :: ele(:,:)

    integer :: n_wann
    complex(dp), allocatable ::mat2(:,:)

    n_wann = size(mat,1)
    allocate(mat2(n_wann,n_wann))

    call zgemm('N','N',n_wann,n_wann,n_wann,(1.D0,0.D0),mat(:,:),n_wann,evecs(:,:),n_wann,(0.D0,0.D0),mat2(:,:),n_wann)
    call zgemm('C','N',n_wann,n_wann,n_wann,(1.D0,0.D0),evecs(:,:),n_wann,mat2(:,:),n_wann,(0.D0,0.D0),ele(:,:),n_wann)

end subroutine

subroutine tic(times,slot)
    !--------------------------------------------------------------------------
    !Accumulates the current wall-clock time into the "start" column of a timing
    !slot. The elapsed time of a slot is times(slot,2)-times(slot,1), summed over
    !all calls (used by response.f90 to print per-section timings). No-op when
    !times is absent.
    !--------------------------------------------------------------------------
    real(dp), optional, intent(inout) :: times(10,2)
    integer, intent(in) :: slot

    if (present(times)) times(slot,1) = times(slot,1) + mpi_wtime()
end subroutine

subroutine toc(times,slot)
    !--------------------------------------------------------------------------
    !Accumulates the current wall-clock time into the "stop" column of a timing
    !slot (see tic). No-op when times is absent.
    !--------------------------------------------------------------------------
    real(dp), optional, intent(inout) :: times(10,2)
    integer, intent(in) :: slot

    if (present(times)) times(slot,2) = times(slot,2) + mpi_wtime()
end subroutine

end module

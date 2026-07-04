module lapack95
    !--------------------------------------------------------------------------
    ! gfortran/reference-LAPACK compatibility shim.
    !
    ! Provides the MKL LAPACK95 generic `heevr` interface actually used by this
    ! project (complex(dp) Hermitian eigensolver) by dispatching to the
    ! reference F77 LAPACK routine zheevr with automatic workspace query.
    !
    ! Only compiled in the gfortran build (see makefile.gfortran); the Intel
    ! build uses MKL's real lapack95 module. Scientific source is unchanged:
    ! `use lapack95` resolves to this shim under gfortran.
    !
    ! Project usage (eval_k_helpers / eval_k):
    !       call heevr(A, w, z=z, uplo='L')
    ! Returns eigenvalues w in ascending order; if z is present, the
    ! eigenvectors are returned as the columns of z. A is used as workspace
    ! and overwritten (matches MKL behaviour; caller does A = z afterwards).
    !--------------------------------------------------------------------------
    implicit none
    private
    integer, parameter :: dp = kind(0.0d0)

    public :: heevr

    interface heevr
        module procedure zheevr_f95
    end interface

contains

    subroutine zheevr_f95(a, w, uplo, z)
        complex(dp), intent(inout) :: a(:,:)
        real(dp),    intent(out)   :: w(:)
        character(len=1), intent(in),  optional :: uplo
        complex(dp),      intent(out), optional :: z(:,:)

        character(len=1) :: ul, jobz
        integer :: n, lda, ldz, m, info, il, iu
        integer :: lwork, lrwork, liwork
        real(dp) :: vl, vu, abstol
        integer,     allocatable :: isuppz(:), iwork(:)
        real(dp),    allocatable :: rwork(:)
        complex(dp), allocatable :: work(:)
        complex(dp), allocatable :: zloc(:,:)
        complex(dp) :: wq(1)
        real(dp)    :: rwq(1)
        integer     :: iwq(1)

        n   = size(a, 1)
        lda = max(1, n)
        ldz = max(1, n)
        ul  = 'U'; if (present(uplo)) ul = uplo
        if (present(z)) then
            jobz = 'V'
        else
            jobz = 'N'
        end if

        allocate(zloc(max(1,n), max(1,n)))
        allocate(isuppz(2*max(1,n)))
        vl = 0.0_dp; vu = 0.0_dp; il = 1; iu = n
        abstol = -1.0_dp   ! use LAPACK default tolerance

        ! --- workspace query ---
        call zheevr(jobz, 'A', ul, n, a, lda, vl, vu, il, iu, abstol, m, w, &
                    zloc, ldz, isuppz, wq, -1, rwq, -1, iwq, -1, info)
        lwork  = max(1, nint(real(wq(1), dp)))
        lrwork = max(1, nint(rwq(1)))
        liwork = max(1, iwq(1))
        allocate(work(lwork), rwork(lrwork), iwork(liwork))

        ! --- actual solve ---
        call zheevr(jobz, 'A', ul, n, a, lda, vl, vu, il, iu, abstol, m, w, &
                    zloc, ldz, isuppz, work, lwork, rwork, lrwork, iwork, liwork, info)

        if (info /= 0) then
            write(*,*) 'lapack95 shim: zheevr failed, info =', info
            error stop 1
        end if

        if (present(z)) z = zloc
    end subroutine zheevr_f95

end module lapack95

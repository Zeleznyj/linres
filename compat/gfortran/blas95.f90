module blas95
    !--------------------------------------------------------------------------
    ! gfortran/reference-BLAS compatibility shim.
    !
    ! Provides the MKL BLAS95 generic `gemm` interface actually used by this
    ! project (complex(dp) and real(dp), with optional transa/transb/alpha/beta)
    ! by dispatching to the reference F77 BLAS routines zgemm/dgemm.
    !
    ! This module is ONLY compiled in the gfortran build (see makefile.gfortran);
    ! the Intel build uses MKL's real blas95 module instead. The scientific
    ! source code is unchanged: `use blas95` resolves to this shim under gfortran.
    !
    ! gemm computes:  C := alpha*op(A)*op(B) + beta*C
    !   op(X) = X (transX='N'), X**T ('T'), or X**H ('C').
    !   Defaults: transa='N', transb='N', alpha=1, beta=0.
    !--------------------------------------------------------------------------
    implicit none
    private
    integer, parameter :: dp = kind(0.0d0)

    public :: gemm, dot, dotc

    interface gemm
        module procedure zgemm_f95, dgemm_f95
    end interface

    ! BLAS95 dot: real dot product  sum(x*y)
    interface dot
        module procedure ddot_f95
    end interface

    ! BLAS95 dotc: conjugated complex dot product  sum(conjg(x)*y)
    interface dotc
        module procedure zdotc_f95
    end interface

contains

    ! sum(x*y) for real vectors (= reference ddot). dot_product is exact here.
    pure function ddot_f95(x, y) result(d)
        real(dp), intent(in) :: x(:), y(:)
        real(dp) :: d
        d = dot_product(x, y)
    end function ddot_f95

    ! sum(conjg(x)*y) for complex vectors (= reference zdotc). The Fortran
    ! intrinsic dot_product conjugates its first argument for complex types,
    ! matching zdotc exactly (and avoiding the COMPLEX-return-value F77 ABI).
    pure function zdotc_f95(x, y) result(d)
        complex(dp), intent(in) :: x(:), y(:)
        complex(dp) :: d
        d = dot_product(x, y)
    end function zdotc_f95

    subroutine zgemm_f95(a, b, c, transa, transb, alpha, beta)
        complex(dp), intent(in)    :: a(:,:), b(:,:)
        complex(dp), intent(inout) :: c(:,:)
        character(len=1), intent(in), optional :: transa, transb
        complex(dp),      intent(in), optional :: alpha, beta

        character(len=1) :: ta, tb
        complex(dp) :: al, be
        integer :: m, n, k, lda, ldb, ldc

        ta = 'N'; if (present(transa)) ta = transa
        tb = 'N'; if (present(transb)) tb = transb
        al = (1.0_dp, 0.0_dp); if (present(alpha)) al = alpha
        be = (0.0_dp, 0.0_dp); if (present(beta))  be = beta

        m = size(c, 1)
        n = size(c, 2)
        if (ta == 'N' .or. ta == 'n') then
            k = size(a, 2)
        else
            k = size(a, 1)
        end if

        lda = max(1, size(a, 1))
        ldb = max(1, size(b, 1))
        ldc = max(1, size(c, 1))

        call zgemm(ta, tb, m, n, k, al, a, lda, b, ldb, be, c, ldc)
    end subroutine zgemm_f95

    subroutine dgemm_f95(a, b, c, transa, transb, alpha, beta)
        real(dp), intent(in)    :: a(:,:), b(:,:)
        real(dp), intent(inout) :: c(:,:)
        character(len=1), intent(in), optional :: transa, transb
        real(dp),         intent(in), optional :: alpha, beta

        character(len=1) :: ta, tb
        real(dp) :: al, be
        integer :: m, n, k, lda, ldb, ldc

        ta = 'N'; if (present(transa)) ta = transa
        tb = 'N'; if (present(transb)) tb = transb
        al = 1.0_dp; if (present(alpha)) al = alpha
        be = 0.0_dp; if (present(beta))  be = beta

        m = size(c, 1)
        n = size(c, 2)
        if (ta == 'N' .or. ta == 'n') then
            k = size(a, 2)
        else
            k = size(a, 1)
        end if

        lda = max(1, size(a, 1))
        ldb = max(1, size(b, 1))
        ldc = max(1, size(c, 1))

        call dgemm(ta, tb, m, n, k, al, a, lda, b, ldb, be, c, ldc)
    end subroutine dgemm_f95

end module blas95

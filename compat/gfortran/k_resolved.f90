module k_resolved
    !--------------------------------------------------------------------------
    ! gfortran local-build STUB for the k_resolved module.
    !
    ! The real k_resolved.f90 performs parallel MPI-IO using the mpi_f08 derived
    ! types MPI_File / MPI_Status, which Intel MPI's `mpi` module exposes but the
    ! OpenMPI legacy `mpi` module (used by mpif90/gfortran here) does not.
    !
    ! k_resolved mode is NOT needed for the local gfortran workflow this build
    ! targets — the cond/she performance baseline, the unit tests, and the
    ! eval_k refactor regression are all response-mode and exercise response_k
    ! directly. This stub keeps linres.x linkable under gfortran; invoking
    ! k_resolved mode aborts with a clear message. Use the Intel/MKL build for
    ! actual k_resolved calculations.
    !--------------------------------------------------------------------------
    use input, only: input_type
    use generic_model, only: gen_model
    implicit none
    private
    public :: calculate_k_resolved_para

contains

    subroutine calculate_k_resolved_para(inp, model)
        type(input_type), intent(in) :: inp
        class(gen_model), allocatable, intent(in) :: model

        write(*,*) 'ERROR: k_resolved mode is not available in the local gfortran build.'
        write(*,*) 'Build with the Intel/MKL toolchain for k_resolved calculations.'
        error stop 1
    end subroutine calculate_k_resolved_para

end module k_resolved

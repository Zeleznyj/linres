module response
!--------------------------------------------------------------------------
!This calculates various linear response quantities using either a wannier
!tb Hamiltonian or an empirical tight-binding Hamiltonian
!--------------------------------------------------------------------------

use mpi
use constants
use input, only: input_type, write_input, read_projs, get_tensor_rank, projs_type
use eval_k, only: response_k
use k_integrate, only: cross_product,integrate_sum_1uc_para,integrate_sum_1uc_boundaries
use k_adaptive, only: integrate_adaptive
use generic_model, only: gen_model
use openmx_pao_model_mod, only: openmx_pao_model
use quantity_specs, only: quantity_unit_factor, quantity_output_label, get_quantity_spec, quantity_spec_t
implicit none

contains

function get_unit_conversion_factor(inp,model) result(f)
    type(input_type), intent(in) :: inp 
    class(gen_model), allocatable, intent(in) :: model
    real(dp) :: f

    real(dp) :: latt_vecs(3,3)
    real(dp) :: vol

    call model%get_latt_vecs(latt_vecs)
    vol = dot_product(latt_vecs(:,1),cross_product(latt_vecs(:,2),latt_vecs(:,3)))

    f = quantity_unit_factor(inp%linres, inp%order, vol)

end function



subroutine calculate_response(inp,model)

    type(input_type), intent(in) :: inp 
    class(gen_model), allocatable, intent(in) :: model

    integer :: i,j,l,m,n,o,q,r,s,l2,par(5),tmp_par(5)
    real(dp), allocatable :: X(:,:), X_t(:,:)
    real(dp), allocatable :: Xtot(:,:), Xtot_t(:,:)
    real(dp) :: t1,t2,t3,t4
    real(dp) :: times(10,2)
    integer :: ierr,rank,ntasks
    integer :: nktot, n_fors
    integer :: n_gam, n_projs, nEf
    real(dp) :: latt_vecs(3,3)
    real(dp) :: vol
    real(dp) :: f
    type(projs_type) :: projs
    integer, allocatable :: atoms(:)
    real(dp), allocatable :: Xlinres(:,:)
    integer :: X_rank
    real(dp), allocatable :: X2(:,:),X3(:,:,:),X4(:,:,:,:)
    real(dp) :: tmp_out(3)
    type(quantity_spec_t) :: qs
    real(dp), allocatable :: err_est(:), diff_half(:)
    logical, allocatable :: drive(:)
    integer(8) :: nk_eval

    times = 0_dp

    call mpi_comm_rank(mpi_comm_world,rank,ierr)
    if (rank == 0) then 
        t1 = mpi_wtime()
    endif
    call mpi_comm_size(mpi_comm_world,ntasks,ierr)

    !------------------------
    !mpi communication test
    allocate(X_t(9,10),Xtot_t(9,10))
    Xtot_t = rank
    call mpi_reduce(X_t,Xtot_t,9*10,mpi_double_precision,mpi_sum,0,mpi_comm_world,ierr)
    if (rank == 0) then 
        write(*,*) 'communication ok'
    endif
    !------------------------

    call model%get_latt_vecs(latt_vecs)

    if (rank == 0) then 
        t2 = mpi_wtime()
    endif

    !if there are projections read the projection definitions
    if (inp%n_projs_inp > 0) then
        call read_projs(projs)
        call model%def_projs(projs)
    endif

    nktot = inp%nk(1)*inp%nk(2)*inp%nk(3)
    !parallelization is the most efficient for commensurate number of kpoints and tasks, but 
    !this doesnt matter in most cases
    if (rank == 0) then
        if ((nktot/ntasks)*ntasks /= nktot) then
            write(*,*) 'Use commensurate number of kpoints and tasks for best result'
        endif
    endif

    allocate(X(inp%n_X,inp%n_params))
    allocate(Xtot(inp%n_X,inp%n_params))
    allocate(X2(3,3))
    allocate(X3(3,3,3))
    allocate(X4(3,3,3,3))

    if (rank == 0) then 
        t3 = mpi_wtime()
    endif

    !integrate the linear response formular over k
    nk_eval = product(int(inp%nk,8))
    if (inp%adaptive%on) then
        allocate(err_est(inp%n_params), diff_half(inp%n_params), drive(inp%n_params))
        do i=1,inp%n_params
            drive(i) = any(inp%adaptive%formulas == inp%params%formula(i))
        end do
        if (.not. any(drive)) stop 'calculation.adaptive.formulas contains none of the calculated formulas'
        call integrate_adaptive(func,inp%n_X*inp%n_params,inp%n_params,drive,inp%nk,latt_vecs, &
            inp%adaptive,X,err_est,diff_half,nk_eval)
        if (rank == 0) call print_errors()
    else
        X = reshape(integrate_sum_1uc_para(func,inp%n_X*inp%n_params,inp%nk,latt_vecs,rank),&
            [inp%n_X,inp%n_params])
    endif
    vol = dot_product(latt_vecs(:,1),cross_product(latt_vecs(:,2),latt_vecs(:,3)))
    
    f = get_unit_conversion_factor(inp,model)
    X = X * f
    qs = get_quantity_spec(inp%linres)

    call mpi_reduce(X,Xtot,inp%n_X*inp%n_params,mpi_double_precision,mpi_sum,0,mpi_comm_world,ierr)

    if (rank == 0) then 
        t4 = mpi_wtime()
    endif

    !prints the output
    if (rank == 0) then
        write(*,*) 'total number of k-points', nk_eval
        write(*,*) 'number of processes', ntasks
        write(*,*) 'reading input took', t2-t1, 's'
        write(*,*) 'calculation took', t4-t3, 's'
        write(*,*) 'time per 1 process and 1000 k points', 1000 * (t4-t3) * ntasks / dble(nk_eval), 's'
        write(*,*) 
        write(*,*) 'Detailed timings:'
        write(*,*) 'velocity matrix elements (eigenbasis) took:', times(1,2)-times(1,1), 's'
        write(*,*) 'constructing Hk took:', times(7,2)-times(7,1), 's'
        write(*,*) 'diagonalizing the Hamiltonian took:', times(8,2)-times(8,1), 's'
        write(*,*) 'constructing the spin/orbital operator (for all projections) took:', times(3,2)-times(3,1), 's'
        write(*,*) 'band curvature (formulas 22, 23) took:', times(2,2)-times(2,1), 's'
        write(*,*) 'matrix elements of spin/orbital operators (and anticommutators) took:', times(4,2)-times(4,1), 's'
        write(*,*) 'evaluating all the linear response formulas for all gammas took:', times(5,2)-times(5,1), 's'
        write(*,*) 'response_k total:', times(6,2)-times(6,1), 's'
        write(*,*) 
        if (len_trim(quantity_output_label(inp%linres, inp%order)) > 0) then
            write(*,*) trim(quantity_output_label(inp%linres, inp%order))
        endif

        
        do l=1,inp%params%n_gammas
            write(*,*) '*****************************'
            write(*,*) 'Gamma: ', inp%params%gammas(l)
            do q=1,inp%params%n_Efs
                if ( inp%params%n_Efs > 1) then
                    write(*,*)
                    write(*,*) 'fermi level:', inp%params%Efs(q)
                endif
                do n=1,inp%params%n_projs
                    if (inp%n_projs_inp > 0 ) then
                        if (inp%params%projs(n)==0) then
                            write(*,*) 'Total:'
                        else
                            write(*,*) 'Projection on atom', inp%params%projs(n)
                        endif
                    endif
                    do m=1,inp%params%n_formulas
                        write(*,*) 'Formula: ', inp%params%formulas(m)
                        do s = 1, inp%params%n_omegas
                            if ( inp%params%n_omegas > 1) then
                                write(*,*)
                                write(*,*) 'Omega:', inp%params%omegas(s)
                            endif
                            tmp_par=[m,q,l,n,s]
                            l2 = inp%params%get_r(tmp_par)
                            if (qs%base_rank == 1) then
                                if (inp%order == 1) then
                                    X2 = reshape(Xtot(:,l2),[3,3])
                                    do i =1,3
                                        !write(*,*) (Xlinres((n-1)*3+i,j),j=1,3)
                                        tmp_out= X2(i,:)
                                        write(*,*) tmp_out
                                    end do
                                elseif (inp%order == 2) then
                                    X3 = reshape(Xtot(:,l2),[3,3,3])
                                    do i=1,3
                                        do j=1,3
                                            do o=1,3
                                                write(*,*) i,j,o, X3(i,j,o)
                                            enddo
                                        enddo
                                    end do
                                endif
                            else if (qs%base_rank == 2) then
                                if (inp%order == 1) then
                                    X3 = reshape(Xtot(:,l2),[3,3,3])
                                    do i=1,3
                                        write(*,*) 'spin_component', i
                                        do j=1,3
                                            tmp_out= X3(i,j,:)
                                            write(*,*) tmp_out
                                        end do
                                        write(*,*)
                                    end do
                                elseif (inp%order == 2) then
                                    X4 = reshape(Xtot(:,l2),[3,3,3,3])
                                    do i=1,3
                                        write(*,*) 'spin_component', i
                                        do j=1,3
                                            do o=1,3
                                                do r=1,3
                                                    write(*,*) j,o,r,X4(i,j,o,r)
                                                end do
                                            end do
                                        end do
                                    end do
                                endif
                            end if
                            write(*,*)
                        end do
                    end do
                end do
            end do
        end do
    endif

    if ( rank == 0 ) then
        write(*,*) 
        write(*,*) '*****************************'
        write(*,*) 'Input parameters'
        write(*,*) 'Calculation:', inp%linres
        write(*,*) 'Order:', inp%order
        write(*,*) 'Model:', inp%model
        write(*,*) 'nk:', inp%nk(:)
        write(*,*) 'gamma:', inp%params%gammas(:)
        write(*,*) 'Ef:', inp%params%Efs(:)
        write(*,*) 'Formulas:', inp%params%formulas(:)
        write(*,*) 'Omegas:', inp%params%omegas(:)
        write(*,*) 'Epsilon:', inp%eps
        write(*,*) 'Temperature:', inp%T
        if (inp%n_projs_inp > 0) then
            write(*,*) 'Projections:', inp%params%projs(:)
        end if
        if (inp%model == 'wann') then
            write(*,*) 'f_type:', model%f_type
        end if
        select type (model)
        type is (openmx_pao_model)
            write(*,*) 'v_type: ', model%v_type
            write(*,*) 'projection: ', model%projection
            write(*,*) 'eig_method: ', model%eig_method
            write(*,*) 's_cut:', model%s_cut
        end select
    endif

    !This just dumps the Xtot array without any formatting (though it is a formatted file in the fortran
    !terminology)
    if (rank == 0 ) then
        write(*,*) 
        write(*,*) '*****************************'
        write(*,*) 'Unformatted output:'

        write(*,*) 'rank: '
        X_rank = get_tensor_rank(inp)
        write(*,*) X_rank

        write(*,*) 'Parameter ranges:'

        write(*,*) 'Formula: '
        do i=1,inp%params%n_formulas
            write(*,*) inp%params%formulas(i)
        end do

        write(*,*) 'Gamma: '
        do i=1,inp%params%n_gammas
            write(*,*) inp%params%gammas(i)
        end do

        write(*,*) 'Fermi: '
        do i=1,inp%params%n_Efs
            write(*,*) inp%params%Efs(i)
        end do

        write(*,*) 'Projection: '
        do i=1,inp%params%n_projs
            write(*,*) inp%params%projs(i)
        end do

        write(*,*) 'Omega: '
        do i=1,inp%params%n_omegas
            write(*,*) inp%params%omegas(i)
        end do

        do l=1,inp%n_params
            par = inp%params%get(l)
            write(*,*) 'Param: ', par(1),par(3),par(2),par(4),par(5)
            do i=1,inp%n_X
                write(*,*) Xtot(i,l)
            end do
        end do
    end if


    contains 

        subroutine print_errors()
            integer :: ip, v(5)
            write(*,*)
            write(*,*) 'Convergence (relative to the largest component of each tensor):'
            write(*,*) '  estimate:  estimated error of the result; *: controls the refinement'
            write(*,*) '             (assumes random signs of the local errors; the true error can be'
            write(*,*) '             several times larger - check by lowering adaptive.tol)'
            write(*,*) '  nk - nk/2: difference between the uniform nk and nk/2 grids'
            write(*,'(A)') '  formula       Ef          gamma      omega  proj   estimate   nk - nk/2'
            do ip=1,inp%n_params
                v = inp%params%get(ip)
                write(*,'(I8,1X,A1,F11.5,ES13.4,F11.5,I6,2ES11.1)') inp%params%formulas(v(1)), merge('*',' ',drive(ip)), &
                    inp%params%Efs(v(2)), inp%params%gammas(v(3)), inp%params%omegas(v(5)), inp%params%projs(v(4)), &
                    err_est(ip), diff_half(ip)
            end do
        end subroutine

        !this is a wrapper for the response_k function so that this function can be sent to k_integrate
        function func(k,n)
            real(dp), intent(in) :: k(3)
            integer, intent(in) :: n
            real(dp) :: func(n)

            real(dp), allocatable :: Xo(:,:)

            call response_k(k,model,inp,Xo,times=times)
            func = reshape(Xo,[inp%n_X*inp%n_params])

        end function

end subroutine

end module

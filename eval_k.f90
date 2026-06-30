module eval_k
use constants
use input
use generic_model
use funcs, only: rotate_matrix_vector_axis
use eval_k_helpers, only: eigen, mat_ele, tic, toc
use response_kernels, only: linres_eval, boltzmann2_eval, spectral_function
use quantity_ops, only: response_quantity, make_quantity
use formula_specs, only: get_formula_spec, formula_spec_t, &
    GAMMA_INV, GAMMA_INV2, GAMMA_OMEGA, GAMMA_PER
implicit none
private
public :: eigen, mat_ele, response_k

contains

subroutine response_k(k,model,inp,X,times)
    !--------------------------------------------------------------------------
    !Evaluates response at one k-point for model and the input parameters in inp
    !
    !Args:
    !   k: the k points
    !   model (class(gen_model)): can be any class that extends the gen_model
    !       class. We only need procedures for creating Hk, vk, lmat and smat from
    !       this class.
    !   inp (type(input_type)): the input type
    !       contains all the necessary information about parameters of the
    !       calculation, in particular the gamma values, Fermi level, projections
    !       and the actual quantity we are calculating
    !       - some parameters stored in inp can contain a range of values, then
    !         the response is calculated for all of them
    ! 
    !Returns:
    !   X: containts the response tensor
    !      format: 
    !       - the first index contains the response for one set of parameters
    !       - it is reshaped to 1d form using the reshape function, to get
    !         the correct form, just reshape it back
    !       - For example, for SHE linear response: X_r = reshape(X(:,l),[3,3,3])
    !       - the second index labels the paramters, each value correpons to one set
    !         of parameters as they are stored in inp%params    
    !--------------------------------------------------------------------------


    real(dp), intent(in) :: k(3)
    class(gen_model) :: model
    type(input_type), intent(in) :: inp
    real(dp), intent(out), allocatable :: X(:,:)
    real(dp), optional, intent(inout) :: times(10,2)

    complex(dp), allocatable :: Hk(:,:)
    complex(dp), allocatable :: vk(:,:,:),vk_dk(:,:,:,:)
    real(dp), allocatable :: w(:)
    complex(dp), allocatable :: vk_ele(:,:,:),vk_dk_ele(:,:,:,:)
    complex(dp), allocatable :: op1_ele(:,:,:)
    integer :: n_wann
    integer :: n_op1,n_op12
    integer :: i,j,l,l2,itr_omg
    real(dp), allocatable :: Xlinres(:,:)
    real(dp), allocatable :: Xboltz2(:,:,:)
    integer :: var(5),formula,gam_l,omg_l, tmp(5)
    real(dp) :: gam,Ef,omg
    logical, allocatable :: calculated(:)
    class(response_quantity), allocatable :: quant
    type(formula_spec_t) :: fs
    logical :: need_vk_dk

    call tic(times,6)

    n_wann = model%n_orb

    call tic(times,7)
    !creates the k-dependent Hamiltonian at point k
    call model%create_Hk(k,Hk)

    call toc(times,7)

    call tic(times,8)

    !finds eigenvalues and eigenfunctions of Hk
    call eigen(Hk,w)

    call toc(times,8)


    if (inp%linres == 'spectrum') then
        call spectral_function(w,inp, X)
        return 
        print *, 'spectrum end'
    endif

    call tic(times,1)

    !constructs the velocity operator
    call model%create_vk(k,vk)
    if (inp%rotate) call rotate_matrix_vector_axis(vk,inp%xaxis,inp%yaxis,inp%zaxis)

    call toc(times,1)

    allocate(vk_ele(n_wann,n_wann,3))

    !n_op1 is the number of first operators in the linear response formula
    n_op1 = inp%n_op1

    allocate(op1_ele(n_wann,n_wann,n_op1))
    allocate(X(inp%n_X,inp%n_params))
    allocate(Xlinres(inp%n_op1,3))
    allocate(Xboltz2(inp%n_op1,3,3))
    allocate(calculated(inp%n_params))
    calculated = .false.
    X = 0_dp

    call tic(times,2)

    !matrix elements of the velocity operator, these are always needed
    do i=1,3
        call mat_ele(vk(:,:,i),Hk,vk_ele(:,:,i))
    end do

    call toc(times,2)

    !construct the first operator op1_ele (polymorphic dispatch on the quantity)
    quant = make_quantity(inp)
    n_op12 = quant%n_op12      ! per-projection operator block size (3 or 9)
    call quant%build_op1(model, inp, k, Hk, vk, vk_ele, op1_ele, times)

    !velocity k-derivatives are needed only by formulas that declare it
    need_vk_dk = .false.
    do i=1,inp%params%n_formulas
        fs = get_formula_spec(inp%params%formulas(i))
        if (fs%needs_vk_dk) need_vk_dk = .true.
    end do
    if ( need_vk_dk ) then
        call model%create_vk_dk(k,vk_dk)
        if (inp%rotate) then
            do i=1,3
                call rotate_matrix_vector_axis(vk_dk(:,:,:,i),inp%xaxis,inp%yaxis,inp%zaxis)
                call rotate_matrix_vector_axis(vk_dk(:,:,i,:),inp%xaxis,inp%yaxis,inp%zaxis)
            end do
            print *, 'Warning : rotated vk_dk is not tested!'
        endif
        allocate(vk_dk_ele(n_wann,n_wann,3,3))
        do i=1,3
            do j=1,3
                call mat_ele(vk_dk(:,:,i,j),Hk,vk_dk_ele(:,:,i,j))
            end do
        end do
    endif

    call tic(times,5)

    !a loop over all the formulas
    do l=1,inp%n_params
        var = inp%params%get(l)
        formula = inp%params%formulas(var(1))
        !formula = inp%params%formula(l)
        Ef = inp%params%Efs(var(2))
        !Ef = inp%params%Ef(l)
        gam_l = var(3)
        gam = inp%params%gammas(gam_l)
        !gam = inp%params%gamma(l)
        omg_l = var(5)
        omg = inp%params%omegas(omg_l)

        !calculate only if this hasn't been previously calculated
        if (calculated(l)) cycle
        
        !the gamma-scaling / distribution strategy is selected from the formula registry
        fs = get_formula_spec(formula)
        select case (fs%gamma_kind)

        !gamma dependence is 1/Gamma: evaluate once at this gamma and distribute
        !(scaled) over all gammas
        case (GAMMA_INV)
            if (fs%needs_eps) then
                Xlinres(:,:) = linres_eval(gam,Ef,w,op1_ele,vk_ele,formula,inp%zero_cutoff,eps=inp%eps)
            else if (fs%needs_T) then
                Xlinres(:,:) = linres_eval(gam,Ef,w,op1_ele,vk_ele,formula,inp%zero_cutoff,T=inp%T)
            endif
            do i=1,inp%params%n_gammas
                !All the projections are calculated together so these have to be properly distributed
                do j=1,inp%params%n_projs
                    do itr_omg = 1, inp%params%n_omegas
                        tmp=[var(1),var(2),i,j,itr_omg]
                        l2 = inp%params%get_r(tmp)
                        X(:,l2) = reshape(Xlinres((j-1)*3+1:(j-1)*3+n_op12,:),[inp%n_X]) * gam / inp%params%gammas(i)
                        calculated(l2) = .true.
                    end do
                end do
            end do

        !gamma dependence is 1/Gamma^2 (the gamma factor is not included in the eval function)
        case (GAMMA_INV2)
            if (fs%needs_vk_dk) then
                Xboltz2 = boltzmann2_eval(Ef,w,op1_ele,vk_ele,inp%T,formula,vk_dk_ele)
            else
                Xboltz2 = boltzmann2_eval(Ef,w,op1_ele,vk_ele,inp%T,formula)
            endif
            do i=1,inp%params%n_gammas
                !All the projections are calculated together so these have to be properly distributed
                do j=1,inp%params%n_projs
                    do itr_omg = 1, inp%params%n_omegas
                        tmp=[var(1),var(2),i,j,itr_omg]
                        l2 = inp%params%get_r(tmp)
                        X(:,l2) = reshape(Xboltz2((j-1)*3+1:(j-1)*3+n_op12,:,:),[inp%n_X]) / inp%params%gammas(i)**2
                        calculated(l2) = .true.
                    end do
                end do
            end do

        !frequency dependent: no gamma reuse, distribute over projections
        case (GAMMA_OMEGA)
            Xlinres(:,:) = linres_eval(gam,Ef,w,op1_ele,vk_ele,formula,inp%zero_cutoff,inp%eps,omega=omg)
            do j=1,inp%params%n_projs
                tmp=[var(1),var(2),var(3),j,var(5)]
                l2 = inp%params%get_r(tmp)
                X(:,l2) = reshape(Xlinres((j-1)*3+1:(j-1)*3+n_op12,:),[inp%n_X])
                calculated(l2) = .true.
            end do

        !other formulas need to be calculated separately for each gamma
        case default
            Xlinres(:,:) = linres_eval(gam,Ef,w,op1_ele,vk_ele,formula,inp%zero_cutoff,inp%eps)
            do j=1,inp%params%n_projs
                do itr_omg = 1, inp%params%n_omegas
                    tmp=[var(1),var(2),var(3),j,itr_omg]
                    l2 = inp%params%get_r(tmp)
                    X(:,l2) = reshape(Xlinres((j-1)*3+1:(j-1)*3+n_op12,:),[inp%n_X])
                    calculated(l2) = .true.
                end do
            end do
        end select
        
    end do

    call toc(times,5)

    call toc(times,6)

end subroutine

end module


module eval_k
use constants
use input
use generic_model
use funcs, only: rotate_matrix_vector_axis, rotate_band_tensor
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

    complex(dp), allocatable :: evecs(:,:)
    real(dp), allocatable :: w(:)
    complex(dp), allocatable :: vk_ele(:,:,:)
    real(dp), allocatable :: curv(:,:,:)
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
    logical :: need_curv

    call tic(times,6)

    !eigenvalues and eigenvectors at k (times slots 7: build H, 8: diagonalize)
    call model%diagonalize(k,w,evecs,times)
    n_wann = size(w)


    if (inp%linres == 'spectrum') then
        call spectral_function(w,inp, X)
        return 
        print *, 'spectrum end'
    endif

    allocate(vk_ele(n_wann,n_wann,3))

    call tic(times,1)

    !matrix elements of the velocity operator in the eigenbasis, these are always needed
    call model%velocity_ele(k,w,evecs,vk_ele)

    call toc(times,1)

    !band curvature is needed only by formulas that declare it; it is computed
    !from the unrotated velocity and rotated together with it
    need_curv = .false.
    do i=1,inp%params%n_formulas
        fs = get_formula_spec(inp%params%formulas(i))
        if (fs%needs_curvature) need_curv = .true.
    end do
    if ( need_curv ) then
        call tic(times,2)
        allocate(curv(n_wann,3,3))
        call model%band_curvature(k,w,evecs,vk_ele,curv)
        if (inp%rotate) then
            call rotate_band_tensor(curv,inp%xaxis,inp%yaxis,inp%zaxis)
            print *, 'Warning : rotated band curvature is not tested!'
        endif
        call toc(times,2)
    endif

    if (inp%rotate) call rotate_matrix_vector_axis(vk_ele,inp%xaxis,inp%yaxis,inp%zaxis)

    !n_op1 is the number of first operators in the linear response formula
    n_op1 = inp%n_op1

    allocate(op1_ele(n_wann,n_wann,n_op1))
    allocate(X(inp%n_X,inp%n_params))
    allocate(Xlinres(inp%n_op1,3))
    allocate(Xboltz2(inp%n_op1,3,3))
    allocate(calculated(inp%n_params))
    calculated = .false.
    X = 0_dp

    !construct the first operator op1_ele (polymorphic dispatch on the quantity)
    quant = make_quantity(inp)
    n_op12 = quant%n_op12      ! per-projection operator block size (3 or 9)
    call quant%build_op1(model, inp, k, evecs, w, vk_ele, op1_ele, times)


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
            if (fs%needs_curvature) then
                Xboltz2 = boltzmann2_eval(Ef,w,op1_ele,vk_ele,inp%T,formula,curv)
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


module response_kernels
!--------------------------------------------------------------------------
!Per-k-point evaluation of the response: sums over bands of matrix elements times
!the formulas. The first order formulas themselves are in formulas.f90.
!eval_k's response_k orchestrates which kernel is called.
!--------------------------------------------------------------------------
use constants
use input, only: input_type, params_type
use fermi_dirac, only: Fermi_Dirac_d1, Fermi_Dirac_d2
use formulas_mod, only: get_formula_spec, formula_spec_t, KERNEL_LINRES, &
    GAMMA_INV, GAMMA_OMEGA, PAIRS_ALL, PAIRS_SYMMETRIC, PAIRS_OCC_EMPTY, &
    PARTS_RE, PARTS_IM
use formulas_mod, only: param_t, bands_t, set_bands, diagonal_formula, pair_formula
implicit none
private
public :: linres_eval_all, boltzmann2_eval, boltzmann2_surface_eval, inter_eval2, &
          spectral_function

!one evaluation of a formula: ind = indices of formula, Ef, gamma, omega in params_type,
!set = number of the (Ef,gamma) combination, col_re/col_im = column in the weights of the
!real and imaginary parts (0: not used by the formula)
type :: eval_t
    integer :: formula, gamma_kind, pairs, ind(4), set, col_re, col_im
    type(param_t) :: p
end type

contains

subroutine linres_eval_all(par,w,mat1,mat2,n_op12,eps,T,zero_cutoff,X)
    !--------------------------------------------------------------------------
    !Evaluates all the linear (first order) formulas for all the parameters. The
    !formulas themselves are in formulas.f90, this routine only does the sums
    !
    !   x_ij = sum_n Re(z_nn) F_diag(n) + sum_{n/=m} [ Re(z_nm) F_re(n,m) + Im(z_nm) F_im(n,m) ]
    !   z_nm = mat1(n,m,i) mat2(m,n,j)
    !
    !1. The matrices are Hermitian, so Re(z_nm) is symmetric and Im(z_nm) antisymmetric.
    !   The sum thus needs only the pairs n < m, with
    !       W_re = F_re(n,m) + F_re(m,n),  W_im = F_im(n,m) - F_im(m,n)
    !2. z does not depend on the parameters and F not on the components i,j. With
    !   z stored as a matrix P(pair,ij) and W as a matrix W(pair,parameter set), all
    !   the results are obtained by one matrix product: x = P^T W.
    !   This is done for blocks of nb pairs, which fit in cache, and separately for
    !   the real and imaginary parts (most formulas use only one of them).
    !   Only the pairs that some of the formulas needs are included, see pair_range.
    !3. The results are distributed to the columns of X (1/gamma scaling, projections).
    !
    !For mat1 the Hermitian part is used; all the operators here are Hermitian.
    !
    !Args:
    !   par: formulas, gammas, Fermi levels, projections and omegas
    !   w: eigenvalues in ascending order
    !   mat1(n,m,:): first operator; the components 3*(j-1)+1:3*(j-1)+n_op12
    !       belong to projection j
    !   mat2(n,m,3): velocity
    !   n_op12: number of components of the first operator per projection
    !   eps, T, zero_cutoff: as in input_type
    !Returns:
    !   X(n_X,n_params): only the columns of first order formulas are set
    !--------------------------------------------------------------------------
    type(params_type), intent(in) :: par
    real(dp), intent(in) :: w(:)
    complex(dp), intent(in) :: mat1(:,:,:), mat2(:,:,:)
    integer, intent(in) :: n_op12
    real(dp), intent(in) :: eps, T, zero_cutoff
    real(dp), intent(inout) :: X(:,:)

    integer, parameter :: nb = 512
    type(eval_t), allocatable :: ev(:)
    type(bands_t), allocatable :: bands(:)      !for each set of (Ef,gamma)
    type(bands_t) :: bn, bm
    real(dp), allocatable :: xs(:,:), xs_re(:,:), xs_im(:,:), P_re(:,:), P_im(:,:), W_re(:,:), W_im(:,:)
    integer :: pn(nb), pm(nb)
    integer :: n_bands, n1, n, m, i, j, q, np, s, n_re, n_im, n_last, m_first

    call list_evaluations(par,eps,T,zero_cutoff,ev)
    if (size(ev) == 0) return

    n_bands = size(w)
    n1 = size(mat1,3)
    n_re = maxval(ev%col_re)
    n_im = maxval(ev%col_im)
    allocate(xs(n1*3,size(ev)), xs_re(n1*3,n_re), xs_im(n1*3,n_im), bands(maxval(ev%set)))
    do q=1,size(ev)
        if (.not. allocated(bands(ev(q)%set)%E)) call set_bands(bands(ev(q)%set),w,ev(q)%p)
    end do

    !-------- n = m --------
    allocate(P_re(n_bands,n1*3), W_re(n_bands,size(ev)))
    do j=1,3
        do i=1,n1
            do n=1,n_bands
                P_re(n,i+(j-1)*n1) = dble(mat1(n,n,i)*mat2(n,n,j))
            end do
        end do
    end do
    do q=1,size(ev)
        call diagonal_formula(ev(q)%formula,ev(q)%p,bands(ev(q)%set),W_re(:,q))
    end do
    xs = 0._dp
    call add_product(n_bands,P_re,W_re,xs)
    deallocate(P_re,W_re)

    !-------- n < m, in blocks of pairs --------
    !not larger than the number of pairs: for small systems, arrays with nb rows are mostly unused
    !and large enough to be mapped and unmapped by the system at every k-point, which is slow
    np = max(1,min(nb,n_bands*(n_bands-1)/2))
    allocate(P_re(np,n1*3), P_im(np,n1*3), W_re(np,n_re), W_im(np,n_im))
    xs_re = 0._dp
    xs_im = 0._dp
    np = 0
    call pair_range(ev,w,n_last,m_first)
    do m=m_first,n_bands
        do n=1,min(m-1,n_last)
            np = np + 1
            pn(np) = n
            pm(np) = m
            if (np == nb .or. (m == n_bands .and. n == min(m-1,n_last))) then
                s = 0
                do q=1,size(ev)
                    if (ev(q)%set /= s) then
                        !energies etc. of the bands n and m of all the pairs
                        s = ev(q)%set
                        call select_bands(bands(s),pn(1:np),bn)
                        call select_bands(bands(s),pm(1:np),bm)
                    endif
                    call pair_weights(ev(q),bn,bm,np,W_re,W_im)
                end do
                call pair_products(mat1,mat2,pn(1:np),pm(1:np),n_re > 0,n_im > 0,P_re,P_im)
                call add_product(np,P_re,W_re,xs_re)
                call add_product(np,P_im,W_im,xs_im)
                np = 0
            endif
        end do
    end do

    do q=1,size(ev)
        if (ev(q)%col_re > 0) xs(:,q) = xs(:,q) + xs_re(:,ev(q)%col_re)
        if (ev(q)%col_im > 0) xs(:,q) = xs(:,q) + xs_im(:,ev(q)%col_im)
    end do
    call distribute(par,ev,xs,n_op12,X)
end subroutine

subroutine list_evaluations(par,eps,T,zero_cutoff,ev)
    !--------------------------------------------------------------------------
    !The formulas and parameters that have to be evaluated. Formulas that scale as
    !1/gamma are evaluated only for the first gamma, formulas that do not depend
    !on omega only for the first omega.
    !--------------------------------------------------------------------------
    type(params_type), intent(in) :: par
    real(dp), intent(in) :: eps, T, zero_cutoff
    type(eval_t), allocatable, intent(out) :: ev(:)

    type(formula_spec_t) :: fs
    integer :: i1, i2, i3, i5, n_omg, ne, n_re, n_im

    allocate(ev(par%n_formulas*par%n_Efs*par%n_gammas*par%n_omegas))
    ne = 0
    n_re = 0
    n_im = 0
    do i2=1,par%n_Efs
        do i3=1,par%n_gammas
            do i1=1,par%n_formulas
                fs = get_formula_spec(par%formulas(i1))
                if (.not. fs%valid .or. fs%kernel /= KERNEL_LINRES) cycle
                if (fs%gamma_kind == GAMMA_INV .and. i3 > 1) cycle
                n_omg = merge(par%n_omegas, 1, fs%gamma_kind == GAMMA_OMEGA)
                do i5=1,n_omg
                    ne = ne + 1
                    ev(ne)%formula = fs%id
                    ev(ne)%gamma_kind = fs%gamma_kind
                    ev(ne)%pairs = fs%pairs
                    ev(ne)%col_re = 0
                    ev(ne)%col_im = 0
                    if (fs%parts /= PARTS_IM) then
                        n_re = n_re + 1
                        ev(ne)%col_re = n_re
                    endif
                    if (fs%parts /= PARTS_RE) then
                        n_im = n_im + 1
                        ev(ne)%col_im = n_im
                    endif
                    ev(ne)%ind = [i1,i2,i3,i5]
                    ev(ne)%set = (i2-1)*par%n_gammas + i3
                    ev(ne)%p = param_t(Ef=par%Efs(i2), gam=par%gammas(i3), omega=par%omegas(i5), &
                        eps=eps, T=T, zero_cutoff=zero_cutoff)
                    if (any(fs%id == [101,102]) .and. par%omegas(i5) < zero_cutoff*epsilon(1._dp)) &
                        stop 'frequency omega is too small'
                end do
            end do
        end do
    end do
    ev = ev(1:ne)
end subroutine

subroutine pair_range(ev,w,n_last,m_first)
    !--------------------------------------------------------------------------
    !The pairs n < m that contribute to at least one of the evaluations are among
    !n <= n_last, m >= m_first. This follows from the declaration `pairs` of the
    !formulas: with PAIRS_OCC_EMPTY only E_n <= Ef <= E_m contributes.
    !--------------------------------------------------------------------------
    type(eval_t), intent(in) :: ev(:)
    real(dp), intent(in) :: w(:)
    integer, intent(out) :: n_last, m_first

    integer :: q

    n_last = 0
    m_first = size(w) + 1
    do q=1,size(ev)
        if (ev(q)%pairs == PAIRS_OCC_EMPTY) then
            n_last = max(n_last, count(w <= ev(q)%p%Ef))
            m_first = min(m_first, count(w < ev(q)%p%Ef) + 1)
        else
            n_last = size(w)
            m_first = 1
        endif
    end do
end subroutine

subroutine select_bands(b,ind,b_sel)
    !b_sel = the bands ind(:) of b
    type(bands_t), intent(in) :: b
    integer, intent(in) :: ind(:)
    type(bands_t), intent(inout) :: b_sel
    b_sel%E = b%E(ind)
    b_sel%L = b%L(ind)
    b_sel%theta = b%theta(ind)
end subroutine

subroutine pair_weights(ev,n,m,np,W_re,W_im)
    !weights of the np pairs of bands (n,m), with the terms (n,m) and (m,n) combined,
    !stored in the columns of W_re and W_im that belong to the evaluation ev
    type(eval_t), intent(in) :: ev
    type(bands_t), intent(in) :: n, m
    integer, intent(in) :: np
    real(dp), intent(inout), contiguous :: W_re(:,:), W_im(:,:)

    real(dp), dimension(np) :: re_nm, im_nm, re_mn, im_mn

    call pair_formula(ev%formula,ev%p,n,m,re_nm,im_nm)
    select case (ev%pairs)
    case (PAIRS_ALL)
        call pair_formula(ev%formula,ev%p,m,n,re_mn,im_mn)
        if (ev%col_re > 0) W_re(1:np,ev%col_re) = re_nm + re_mn
        if (ev%col_im > 0) W_im(1:np,ev%col_im) = im_nm - im_mn
    case (PAIRS_SYMMETRIC)
        if (ev%col_re > 0) W_re(1:np,ev%col_re) = 2*re_nm
        if (ev%col_im > 0) W_im(1:np,ev%col_im) = 2*im_nm
    case (PAIRS_OCC_EMPTY)
        !E_n <= E_m, so the term (m,n) is zero
        if (ev%col_re > 0) W_re(1:np,ev%col_re) = re_nm
        if (ev%col_im > 0) W_im(1:np,ev%col_im) = im_nm
    end select
end subroutine

subroutine pair_products(mat1,mat2,pn,pm,need_re,need_im,P_re,P_im)
    !real and imaginary parts (if needed) of z_nm = mat1(n,m,i) mat2(m,n,j) for the
    !pairs (pn,pm)
    complex(dp), intent(in) :: mat1(:,:,:), mat2(:,:,:)
    integer, intent(in) :: pn(:), pm(:)
    logical, intent(in) :: need_re, need_im
    real(dp), intent(inout) :: P_re(:,:), P_im(:,:)

    real(dp), dimension(size(pn),size(mat1,3)) :: a_re, a_im
    real(dp), dimension(size(pn)) :: v_re, v_im
    complex(dp) :: a
    integer :: i, j, p, c

    do i=1,size(mat1,3)
        do p=1,size(pn)
            a = 0.5_dp*(mat1(pn(p),pm(p),i) + conjg(mat1(pm(p),pn(p),i)))
            a_re(p,i) = dble(a)
            a_im(p,i) = aimag(a)
        end do
    end do
    c = 0
    do j=1,3
        do p=1,size(pn)
            v_re(p) =  dble(mat2(pn(p),pm(p),j))
            v_im(p) = -aimag(mat2(pn(p),pm(p),j))    !mat2(m,n) = conjg(mat2(n,m))
        end do
        do i=1,size(mat1,3)
            c = c + 1
            if (need_re) P_re(1:size(pn),c) = a_re(:,i)*v_re - a_im(:,i)*v_im
            if (need_im) P_im(1:size(pn),c) = a_re(:,i)*v_im + a_im(:,i)*v_re
        end do
    end do
end subroutine

subroutine add_product(n,P,W,xs)
    !xs = xs + P^T W, with the first n rows of P and W
    integer, intent(in) :: n
    real(dp), intent(in), contiguous :: P(:,:), W(:,:)
    real(dp), intent(inout), contiguous :: xs(:,:)
    if (size(W,2) == 0) return
    call dgemm('T','N',size(xs,1),size(W,2),n,1._dp,P,size(P,1),W,size(W,1),1._dp,xs,size(xs,1))
end subroutine

subroutine distribute(par,ev,xs,n_op12,X)
    !copies the results to the columns of X for all gammas, projections and omegas
    type(params_type), intent(in) :: par
    type(eval_t), intent(in) :: ev(:)
    real(dp), intent(in) :: xs(:,:)
    integer, intent(in) :: n_op12
    real(dp), intent(inout) :: X(:,:)

    integer :: q, i1, i2, i3, i4, i5, i, j, l, n1, gam_range(2), omg_range(2)
    real(dp) :: scale

    n1 = size(xs,1)/3
    do q=1,size(ev)
        i1 = ev(q)%ind(1)
        i2 = ev(q)%ind(2)
        gam_range = ev(q)%ind(3)
        if (ev(q)%gamma_kind == GAMMA_INV) gam_range = [1,par%n_gammas]
        omg_range = ev(q)%ind(4)
        if (ev(q)%gamma_kind /= GAMMA_OMEGA) omg_range = [1,par%n_omegas]
        do i3=gam_range(1),gam_range(2)
            scale = 1._dp
            if (ev(q)%gamma_kind == GAMMA_INV) scale = ev(q)%p%gam/par%gammas(i3)
            do i4=1,par%n_projs
                do i5=omg_range(1),omg_range(2)
                    l = par%get_r([i1,i2,i3,i4,i5])
                    do j=1,3
                        do i=1,n_op12
                            X(i+n_op12*(j-1),l) = scale*xs((j-1)*n1+(i4-1)*3+i,q)
                        end do
                    end do
                end do
            end do
        end do
    end do
end subroutine

recursive function boltzmann2_eval(Ef,w,mat1,vmat,T,formula,curv) result(x)
    !--------------------------------------------------------------------------
    !Evaluates second-order Boltzmann formula
    !
    !THe output has units of C^2*Ang^2/(eV)^2*[mat1]
    !
    !Args:
    !   curv: band curvature curv(n,j,k) = 1/hbar^2 d^2E_n/dk_j dk_k, shape
    !       (n,3,3), as returned by gen_model%band_curvature; needed for
    !       formulas 22 and 23
    !--------------------------------------------------------------------------

    real(dp), intent(in) :: Ef
    real(dp), intent(in) :: w(:)
    complex(dp), intent(in) :: mat1(:,:,:)
    complex(dp), intent(in) :: vmat(:,:,:)
    real(dp), intent(in) :: T
    integer, intent(in) :: formula
    real(dp), intent(in), optional :: curv(:,:,:)

    real(dp), allocatable :: x(:,:,:)

    integer :: i,j,k,n,n_wann
    real(dp) :: f,kT
    integer :: nmat1

    n_wann = size(w)
    nmat1 = size(mat1,3)
    allocate(x(nmat1,3,3))
    x = 0_dp

    if (formula == 21) then

        do n=1,n_wann
            f = Fermi_Dirac_d2(w(n),Ef,T)
            do i=1,nmat1
                do j=1,3
                    do k=1,3
                        x(i,j,k) = x(i,j,k) + mat1(n,n,i) * vmat(n,n,j) * vmat(n,n,k) * f
                    end do
                end do
            end do
        end do

        x = x/2.0_dp

    elseif (formula == 22) then
        if (.not. present(curv) ) then
            stop 'curv must be present for formula 22'
        end if
        do n=1,n_wann
            f = Fermi_Dirac_d1(w(n),Ef,T)
            do i=1,nmat1
                do j=1,3
                    do k=1,3
                        x(i,j,k) = x(i,j,k) + mat1(n,n,i) * curv(n,j,k) * f
                    end do
                end do
            end do
        end do
    elseif (formula == 23) then
        x = boltzmann2_eval(Ef,w,mat1,vmat,T,21) + boltzmann2_eval(Ef,w,mat1,vmat,T,22,curv)
    elseif (formula /= 0) then
        stop 'wrong formula switch'
    endif

    if (any(formula == [21,22])) then
        !prefactors
        x = eele**2 * ( hbar / 2 )**2 * x
        !units (so that the output is in 1/(Omega*V))
        !x = eele**3 * ( hbar / 2 )**2 * x
        !x = x / eV**2
    endif

end function

function boltzmann2_surface_eval(Ef,w,vmat,T,formula,normal) result(x)
    !--------------------------------------------------------------------------
    !Evaluates second-order Boltzmann formula at boundaries of Brillouin zone
    !Not used anywhere right now.
    !--------------------------------------------------------------------------

    real(dp), intent(in) :: Ef
    real(dp), intent(in) :: w(:)
    complex(dp), intent(in) :: vmat(:,:,:)
    real(dp), intent(in) :: T
    integer, intent(in) :: formula
    real(dp), intent(in) :: normal(3)

    real(dp) :: x(3,3,3)

    real(dp) :: f,kT
    integer :: n,n_wann,i,j,k

    n_wann = size(w)

    x = 0_dp

    kT = kB * T
    if (formula == 24) then
        do n=1,n_wann
            if ( abs( (w(n) - Ef) / kT ) > 50 ) then
                f = 0._dp
            else
                f = -1 / kT / (1 + exp( (w(n) - Ef) / kT ))**(2) * exp( (w(n) - Ef) / kT )
            endif
            do i=1,3
                do j=1,3
                    do k=1,3
                        x(i,j,k) = x(i,j,k) + vmat(n,n,i) * vmat(n,n,k) * normal(j) * f
                    end do
                end do
            end do
        end do
    else
        stop 'wrong formula switch'
    endif

    !prefactors
    x = eele**3 * ( hbar / 2 )**2 * x
    !units (so that the output is in 1/(Omega*V))
    x = x / eV**2

end function

function inter_eval2(gam,Ef,w,mat1,mat2) result(x)
    !--------------------------------------------------------------------------
    !Same as inter_eval, except it evaluates the formula:
    !   2e\hbar \sum_{n\neq m} Im(mat1_nm * mat2_nm) (gam**2-(E_kn-E_km)**2)
    !       / ((E_kn-E_km)**2+gam**2) * f_kn
    !--------------------------------------------------------------------------

    real(dp), intent(in) :: gam
    real(dp), intent(in) :: Ef
    real(dp), intent(in) :: w(:)
    complex(dp), intent(in) :: mat1(:,:)
    complex(dp), intent(in) :: mat2(:,:)

    real(dp) :: x

    integer :: n_wann
    integer :: n,m
    real(dp) :: f

    n_wann = size(w)

    x = 0._dp
    do n=1,n_wann
        do m=1,n_wann
            if ( n /= m) then

                if (w(n) < Ef) then
                    f =  (( w(n) - w(m) ) ** 2.D0 - gam ** 2.D0 ) / ( ( w(n) - w(m) ) ** 2.D0 + gam ** 2.D0 ) ** 2.D0
                    x = x + aimag(mat1(n,m)*mat2(m,n)) * f
                end if

            endif
        end do
    end do

    x = x * 2
    x = x * eele * hbar

end function

subroutine spectral_function(w,inp,X)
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
    !   X: spectral function
    !--------------------------------------------------------------------------


    type(input_type), intent(in) :: inp
    real(dp), intent(out), allocatable :: X(:,:)
    real(dp), intent(in) :: w(:)
    integer :: n_wann
    integer :: n_gam,nEf
    integer :: i,j,l,m,n,q
    integer :: var(5),formula,gam_l,omg_l, tmp(5)
    real(dp) :: gam,Ef, coeff

    allocate(X(inp%n_X,inp%n_params))

    n_wann = size(w)
    do l=1, inp%n_params
        var = inp%params%get(l)
        Ef = inp%params%Efs(var(2))
        gam = inp%params%gammas(var(3))
        coeff=(gam/pi)/n_wann*eV
        X(1,l) = 0.0_dp
        do i=1, n_wann
            X(1,l) = X(1,l) + coeff/((w(i)-Ef)**2 + gam**2)
            ! print *, 'w(i)', w(i), 'A', coeff/((w(i)-Ef)**2 + gam**2)
        end do
    end do

end subroutine

end module

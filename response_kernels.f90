module response_kernels
!--------------------------------------------------------------------------
!Per-k-point response evaluation kernels (the actual response formulas).
!
!Extracted verbatim from eval_k. These are pure array math (no BLAS/LAPACK/MPI),
!so they can be unit-tested in isolation. eval_k's response_k orchestrates which
!kernel is called and how the result is scaled/distributed.
!--------------------------------------------------------------------------
use constants
use input, only: input_type, params_type
use funcs, only: Fermi_Dirac_d1, Fermi_Dirac_d2
use formula_specs, only: get_formula_spec, formula_spec_t, KERNEL_LINRES, &
    GAMMA_INV, GAMMA_OMEGA
implicit none
private
public :: linres_eval, linres_eval_all, boltzmann2_eval, boltzmann2_surface_eval, inter_eval2, &
          spectral_function

contains

function linres_eval(gam,Ef,w,mat1,mat2,formula,zero_cutoff,eps,T,omega) result(x)
    !--------------------------------------------------------------------------
    !Evaluates the interband linear response formula at point k.
    !
    !At this point this evaluates only linear response to electric field
    !Then units are: C*Ang/eV*[mat1]
    !--------------------------------------------------------------------------

    real(dp), intent(in) :: gam
    real(dp), intent(in) :: Ef
    real(dp), intent(in) :: w(:)
    complex(dp), intent(in) :: mat1(:,:,:)
    complex(dp), intent(in) :: mat2(:,:,:)
    integer, intent(in) :: formula
    real(dp), intent(in) :: zero_cutoff
    real(dp), intent(in), optional :: eps
    real(dp), intent(in), optional :: T
    real(dp), intent(in), optional :: omega

    real(dp), allocatable :: x(:,:)

    integer :: i,j,n,m,n_wann
    integer :: nmat1,nmat2
    real(dp) :: f,f2,f3,w_nm,inv_w_nm
    complex(dp), allocatable :: vec1(:),vec2(:),vec3(:),vec4(:)
    complex(dp), allocatable :: mat3(:,:)
    real(dp) :: machine_eps

    n_wann = size(w)
    allocate(vec1(n_wann**2),vec2(n_wann**2),vec3(n_wann**2),vec4(n_wann**2))
    allocate(mat3(n_wann,n_wann))

    nmat1 = size(mat1,3)
    nmat2 = size(mat2,3)

    if (.not. allocated(x)) then
        allocate(x(nmat1,nmat2))
    endif
    x = 0._dp

    if (formula == 1) then
        if (.not. present(eps)) stop 'you must provide epsilon'
        do n=1,n_wann
            do i=1,nmat1
                do j=1,nmat2
                    !Representing the delta function, using the Poisson kernel
                    x(i,j) = x(i,j) + mat1(n,n,i) * mat2(n,n,j) * (-eps / ( eps**2 + (w(n)-Ef)**2 ) / pi)
                end do
            end do
        end do
        x = x * (eele) * hbar / (2*gam)

    elseif (formula == 2) then
        do n=1,n_wann
            do m=1,n_wann
                f = gam**2 / ( ((Ef-w(n))**2 + gam**2) * ((Ef-w(m))**2 + gam**2) )
                do i=1,nmat1
                    do j=1,nmat2
                        x(i,j) = x(i,j) + dble(mat1(n,m,i)*mat2(m,n,j)) * (-f)
                    end do
                end do
            end do
        end do
        x = x * (eele)*hbar/pi

    elseif (formula == 3) then
        if (.not. present(T)) stop 'you must provide T'
        do n=1,n_wann
            f = Fermi_Dirac_d1(w(n),Ef,T)
            do i=1,nmat1
                do j=1,nmat2
                    x(i,j) = x(i,j) + mat1(n,n,i) * mat2(n,n,j) * f
                end do
            end do
        end do
        x = x * (eele) * hbar / (2*gam)

    elseif (formula == 11) then
        do n=1,n_wann
            do m=1,n_wann
                if ( n /= m) then
                    if ((w(n) < Ef .and. w(m) > Ef)) then
                        f =  (-( w(n) - w(m) ) ** 2.D0 + gam ** 2.D0 ) / ( ( ( w(n) - w(m) ) ** 2.D0 + gam ** 2.D0 ) ** 2.D0 )
                        do i=1,nmat1
                            do j=1,nmat2
                                x(i,j) = x(i,j) + dimag(mat1(n,m,i)*mat2(m,n,j)) * f
                            end do
                        end do
                    end if
                endif
            end do
        end do
        x = x * 2
        x = x * eele * hbar

    elseif (formula == 12) then
        machine_eps = epsilon(machine_eps)
        do n=1,n_wann
            do m=1,n_wann
                if ( n /= m) then
                    !if w(n) == w(m) then f+f2+f3 = 0 so we can skip this
                    !otherwise this would result in NaNs
                    if ( abs(w(n)-w(m)) / abs(w(n)+w(m)) > zero_cutoff * machine_eps ) then
                        f =  gam * (w(m)-w(n)) / ( ((Ef-w(n))**2 + gam**2) * ((Ef-w(m))**2 + gam**2) )
                        f2 = 2 * gam / ( (w(n)-w(m)) * ((Ef-w(m))**2 + gam**2) )
                        f3 = 2 / (w(n)-w(m))**2 * dimag(log((w(m)-Ef-ii*gam) / (w(n)-Ef-ii*gam)))
                        do i=1,nmat1
                            do j=1,nmat2
                                x(i,j) = x(i,j) - dimag(mat1(n,m,i)*mat2(m,n,j)) * (f + f2 + f3)
                            end do
                        end do
                    endif
                endif
            end do
        end do
        x = x * eele * hbar / (2*pi)

    ! Real part without intra-band term (so, Drude peak is disregarded)
    elseif (formula == 101) then
        machine_eps = epsilon(machine_eps)
        if (.not. present(omega)) then
            stop 'frequency omega is undefined'
        endif
        if (omega < zero_cutoff * machine_eps) then
            stop 'frequency omega is too small'
        endif
        do n=1,n_wann
            if ( w(n) <= Ef ) then
            ! n is an occupied state
                do m=1,n_wann
                    if ( w(m) > Ef ) then
                    ! m is an unoccupied state
                        f =  gam / (omega*( (omega -w(m)+w(n))**2 + gam**2 ))
                        do i=1,nmat1
                            do j=1,nmat2
                                x(i,j) = x(i,j) + dreal(mat1(n,m,i)*mat2(m,n,j)) * f
                            end do
                        end do
                    endif
                enddo
            endif
        end do
        x = x * (-eele) * hbar
    ! Imaginary part
    elseif (formula == 102) then
        machine_eps = epsilon(machine_eps)
        if (.not. present(omega)) then
            stop 'frequency omega is undefined'
        endif
        if (omega < zero_cutoff * machine_eps) then
            stop 'frequency omega is too small'
        endif
        do n=1,n_wann
            if ( w(n) <= Ef ) then
            ! n is an occupied state
                do m=1,n_wann
                    if ( w(m) > Ef ) then
                    ! m is an unoccupied state
                        f =  gam / (omega*( (omega + w(n) - w(m))**2 + gam**2 ))
                        do i=1,nmat1
                            do j=1,nmat2
                                x(i,j) = x(i,j) + dimag(mat1(n,m,i)*mat2(m,n,j)) * f
                            end do
                        end do
                    endif
                enddo
            endif
        end do
        x = x * (-eele) * hbar
    ! Anothor formula for real-part interband optical conductivity
    ! (heavier than 101, but more precise in low energy and finite gamma region)
    elseif (formula == 103) then
        machine_eps = epsilon(machine_eps)
        if (.not. present(omega)) then
            stop 'frequency omega is undefined'
        endif
        do n=1,n_wann
            if ( w(n) <= Ef ) then
            ! n is an occupied state
                do m=1,n_wann
                    if ( w(m) > Ef ) then
                    ! m is an unoccupied state
                        w_nm=w(n)-w(m)
                        if ( abs(w_nm) / abs(w(n)+w(m)) > zero_cutoff * machine_eps ) then
                            inv_w_nm=w_nm/(w_nm**2+gam**2)
                            ! f = 1._dp/( w_nm * ( (omega + w_nm)**2 + gam**2 ) )
                            ! f2= 1._dp/( w_nm * ( (omega - w_nm)**2 + gam**2 ) )
                            f = inv_w_nm/( (omega - w_nm)**2 + gam**2 )
                            f2= inv_w_nm/( (omega + w_nm)**2 + gam**2 )
                            do i=1,nmat1
                                do j=1,nmat2
                                    x(i,j) = x(i,j) + f * ( (omega - w_nm)*dimag(mat2(n,m,j)*mat1(m,n,i)) - gam*dreal(mat2(n,m,j)*mat1(m,n,i)) ) &
                                                    + f2* ( (omega + w_nm)*dimag(mat1(n,m,i)*mat2(m,n,j)) - gam*dreal(mat1(n,m,i)*mat2(m,n,j)) )
                                end do
                            end do
                        endif
                    endif
                enddo
            endif
        end do
        x = x * (-eele) * hbar
    ! Anothor formula for imag-part interband optical conductivity
    ! (heavier than 102, but more precise in low energy and finite gamma region)
    elseif (formula == 104) then
        machine_eps = epsilon(machine_eps)
        if (.not. present(omega)) then
            stop 'frequency omega is undefined'
        endif
        do n=1,n_wann
            if ( w(n) <= Ef ) then
            ! n is an occupied state
                do m=1,n_wann
                    if ( w(m) > Ef ) then
                    ! m is an unoccupied state
                        w_nm=w(n)-w(m)
                        if ( abs(w_nm) / abs(w(n)+w(m)) > zero_cutoff * machine_eps ) then
                            ! f = 1._dp/( w_nm * ( (omega + w_nm)**2 + gam**2 ) )
                            ! f2= 1._dp/( w_nm * ( (omega - w_nm)**2 + gam**2 ) )
                            inv_w_nm=w_nm/(w_nm**2+gam**2)
                            f = inv_w_nm/( (omega - w_nm)**2 + gam**2 )
                            f2= inv_w_nm/( (omega + w_nm)**2 + gam**2 )
                            do i=1,nmat1
                                do j=1,nmat2
                                    x(i,j) = x(i,j) - f * ( (omega - w_nm)*dreal(mat2(n,m,j)*mat1(m,n,i)) + gam*dimag(mat2(n,m,j)*mat1(m,n,i)) ) &
                                                    - f2* ( (omega + w_nm)*dreal(mat1(n,m,i)*mat2(m,n,j)) + gam*dimag(mat1(n,m,i)*mat2(m,n,j)) )
                                end do
                            end do
                        endif
                    endif
                enddo
            endif
        end do
        x = x * (-eele) * hbar
    elseif (formula /= 0) then
        stop 'wrong intraband switch'
    endif


end function

subroutine linres_eval_all(par,w,mat1,mat2,n_op12,eps,T,zero_cutoff,X)
    !--------------------------------------------------------------------------
    !Evaluates all the linear (first order) formulas for all parameters at once.
    !The formulas are those of linres_eval, which is kept as the reference
    !implementation (tests/unit/test_kernels compares the two).
    !
    !Every formula has the form
    !   x(i,j) = sum_{n<m} [ Re z_nm(i,j) Wr(nm) + Im z_nm(i,j) Wi(nm) ] + diagonal terms,
    !   z_nm(i,j) = mat1(n,m,i) mat2(m,n,j),
    !where only the weights Wr, Wi depend on the formula, gamma, Ef and omega.
    !The products z are thus formed once, and the sum over band pairs for all
    !parameter sets is a matrix product (dgemm). Pairs are processed in blocks
    !that fit in cache.
    !
    !mat2 (velocity) is assumed Hermitian. For mat1 its Hermitian part is used,
    !which is exact for the formulas that sum over all n,m (2, 12) and the same
    !for all the others when mat1 is Hermitian, as all the operators here are.
    !
    !Formula 12: for w(n) -> w(m) the three terms of the formula diverge and
    !cancel. For close levels the expansion of the sum is used instead, so that
    !(nearly) degenerate pairs do not give numerical noise.
    !
    !Args:
    !   par: formulas, gammas, Fermi levels, projections and omegas
    !   w: eigenvalues in ascending order
    !   mat1(n,m,:): first operator; block j of size 3*(j-1)+1:3*(j-1)+n_op12
    !       belongs to projection j
    !   mat2(n,m,3): velocity
    !   n_op12: number of components of the first operator per projection
    !   eps, T, zero_cutoff: as in input_type
    !Returns:
    !   X(n_X,n_params): only the columns of first order formulas are set
    !--------------------------------------------------------------------------
    type(params_type), intent(in) :: par
    real(dp), intent(in) :: w(:)
    complex(dp), intent(in), contiguous :: mat1(:,:,:), mat2(:,:,:)
    integer, intent(in) :: n_op12
    real(dp), intent(in) :: eps, T, zero_cutoff
    real(dp), intent(inout) :: X(:,:)

    integer, parameter :: nb = 512
    type :: cfg_t
        integer :: iform, formula, ief, igam, iomg, kind
        real(dp) :: ef, gam, omg, pref
        logical :: re, im, dia
    end type
    type(cfg_t), allocatable :: cfg(:)
    type(formula_spec_t) :: fs
    integer :: n, m, n1, i, j, c, l, i1, i2, i3, i4, i5, q, ncfg, np, n0, nn, nr, ni, nd, ncol
    integer :: g1, g2, o1, o2, par5(5)
    logical :: need_re, need_im
    integer, allocatable :: colr(:), coli(:), cold(:), pn(:), pm(:)
    real(dp), allocatable :: Pr(:,:), Pi_(:,:), Wr(:,:), Wi(:,:), Xs(:,:), Pd(:,:), Wd(:,:)
    real(dp), allocatable :: ar(:,:), ai(:,:), br(:,:), bi(:,:), wn(:), wm(:), lor(:,:), th(:,:)
    real(dp), allocatable :: wr1(:), wi1(:)
    real(dp) :: scale

    n1 = size(w)
    ncol = size(mat1,3)*3

    !-------- list of the distinct evaluations --------
    allocate(cfg(par%n_formulas*par%n_Efs*par%n_gammas*par%n_omegas))
    ncfg = 0
    do i1=1,par%n_formulas
        fs = get_formula_spec(par%formulas(i1))
        if (.not. fs%valid .or. fs%kernel /= KERNEL_LINRES) cycle
        g2 = par%n_gammas
        if (fs%gamma_kind == GAMMA_INV) g2 = 1
        o2 = 1
        if (fs%gamma_kind == GAMMA_OMEGA) o2 = par%n_omegas
        do i2=1,par%n_Efs
            do i3=1,g2
                do i5=1,o2
                    ncfg = ncfg + 1
                    associate (c1 => cfg(ncfg))
                    c1%iform = i1; c1%formula = fs%id; c1%kind = fs%gamma_kind
                    c1%ief = i2; c1%igam = i3; c1%iomg = i5
                    c1%ef = par%Efs(i2); c1%gam = par%gammas(i3); c1%omg = par%omegas(i5)
                    c1%re = any(fs%id == [2,101,103,104])
                    c1%im = any(fs%id == [11,12,102,103,104])
                    c1%dia = any(fs%id == [1,2,3])
                    select case (fs%id)
                    case (1,3);     c1%pref = eele*hbar/(2*c1%gam)
                    case (2);       c1%pref = eele*hbar/pi
                    case (11);      c1%pref = 2*eele*hbar
                    case (12);      c1%pref = eele*hbar/(2*pi)
                    case (101:104); c1%pref = -eele*hbar
                        if (fs%id <= 102 .and. c1%omg < zero_cutoff*epsilon(1._dp)) stop 'frequency omega is too small'
                    case default;   stop 'linres_eval_all: formula not implemented'
                    end select
                    end associate
                end do
            end do
        end do
    end do
    if (ncfg == 0) return

    allocate(colr(ncfg), coli(ncfg), cold(ncfg), Xs(ncol,ncfg))
    colr = pack([(i,i=1,ncfg)], cfg(1:ncfg)%re, [(0,i=1,ncfg)])
    coli = pack([(i,i=1,ncfg)], cfg(1:ncfg)%im, [(0,i=1,ncfg)])
    cold = pack([(i,i=1,ncfg)], cfg(1:ncfg)%dia, [(0,i=1,ncfg)])
    nr = count(cfg(1:ncfg)%re); ni = count(cfg(1:ncfg)%im); nd = count(cfg(1:ncfg)%dia)
    need_re = nr > 0; need_im = ni > 0
    Xs = 0._dp

    !-------- diagonal terms --------
    if (nd > 0) then
        allocate(Pd(n1,ncol), Wd(n1,nd))
        c = 0
        do j=1,3
            do i=1,ncol/3
                c = c + 1
                do n=1,n1
                    Pd(n,c) = dble(mat1(n,n,i)*mat2(n,n,j))
                end do
            end do
        end do
        do q=1,nd
            associate (c1 => cfg(cold(q)))
            select case (c1%formula)
            case (1)
                Wd(:,q) = -eps/(eps**2 + (w-c1%ef)**2)/pi
            case (2)
                Wd(:,q) = -c1%gam**2/((w-c1%ef)**2 + c1%gam**2)**2
            case (3)
                do n=1,n1
                    Wd(n,q) = Fermi_Dirac_d1(w(n),c1%ef,T)
                end do
            end select
            end associate
        end do
        call add_product(n1,Pd,n1,Wd,nd,cold)
    endif

    !-------- pairs n < m --------
    if ((need_re .or. need_im) .and. n1 > 1) then
        !band-resolved quantities for every (Ef,gamma): Lorentzian and phase
        allocate(lor(n1,ncfg), th(n1,ncfg))
        do q=1,ncfg
            if (.not. any(cfg(q)%formula == [2,12])) cycle
            lor(:,q) = 1._dp/((w-cfg(q)%ef)**2 + cfg(q)%gam**2)
            if (cfg(q)%formula == 12) th(:,q) = atan2(-cfg(q)%gam,w-cfg(q)%ef)
        end do
        allocate(pn(nb), pm(nb), wn(nb), wm(nb), ar(nb,ncol/3), ai(nb,ncol/3), br(nb,3), bi(nb,3))
        allocate(wr1(nb), wi1(nb))
        if (need_re) allocate(Pr(nb,ncol), Wr(nb,nr))
        if (need_im) allocate(Pi_(nb,ncol), Wi(nb,ni))

        np = 0
        do m=2,n1
            n0 = 1
            do while (n0 <= m-1)
                nn = min(m-n0,nb-np)
                do n=n0,n0+nn-1
                    pn(np+n-n0+1) = n
                    pm(np+n-n0+1) = m
                end do
                np = np + nn
                n0 = n0 + nn
                if (np == nb) call do_block()
            end do
        end do
        if (np > 0) call do_block()
    endif

    !-------- distribute over the parameters --------
    do q=1,ncfg
        associate (c1 => cfg(q))
        Xs(:,q) = Xs(:,q)*c1%pref
        g1 = c1%igam; g2 = c1%igam
        if (c1%kind == GAMMA_INV) g2 = par%n_gammas
        o1 = c1%iomg; o2 = c1%iomg
        if (c1%kind /= GAMMA_OMEGA) o2 = par%n_omegas
        do i3=g1,g2
            scale = 1._dp
            if (c1%kind == GAMMA_INV) scale = c1%gam/par%gammas(i3)
            do i4=1,par%n_projs
                do i5=o1,o2
                    par5 = [c1%iform,c1%ief,i3,i4,i5]
                    l = par%get_r(par5)
                    do j=1,3
                        do i=1,n_op12
                            X(i+n_op12*(j-1),l) = scale*Xs((j-1)*(ncol/3)+(i4-1)*3+i,q)
                        end do
                    end do
                end do
            end do
        end do
        end associate
    end do

contains

    subroutine add_product(nrow,P,ldp,Wt,nw,cols)
        !Xs(:,cols) += P^T Wt
        integer, intent(in) :: nrow, ldp, nw, cols(:)
        real(dp), intent(in) :: P(ldp,*), Wt(ldp,*)
        real(dp) :: tmp(ncol,nw)
        integer :: s1
        call dgemm('T','N',ncol,nw,nrow,1._dp,P,ldp,Wt,ldp,0._dp,tmp,ncol)
        do s1=1,nw
            Xs(:,cols(s1)) = Xs(:,cols(s1)) + tmp(:,s1)
        end do
    end subroutine

    subroutine do_block()
        integer :: p, qq
        complex(dp) :: z

        do p=1,np
            wn(p) = w(pn(p)); wm(p) = w(pm(p))
        end do
        do i=1,ncol/3
            do p=1,np
                z = 0.5_dp*(mat1(pn(p),pm(p),i) + conjg(mat1(pm(p),pn(p),i)))
                ar(p,i) = dble(z); ai(p,i) = aimag(z)
            end do
        end do
        do j=1,3
            !mat2(m,n) = conjg(mat2(n,m))
            do p=1,np
                z = mat2(pn(p),pm(p),j)
                br(p,j) = dble(z); bi(p,j) = -aimag(z)
            end do
        end do
        do j=1,3
            do i=1,ncol/3
                c = (j-1)*(ncol/3) + i
                if (need_re) Pr(1:np,c) = ar(1:np,i)*br(1:np,j) - ai(1:np,i)*bi(1:np,j)
                if (need_im) Pi_(1:np,c) = ar(1:np,i)*bi(1:np,j) + ai(1:np,i)*br(1:np,j)
            end do
        end do

        do qq=1,ncfg
            if (cfg(qq)%re .or. cfg(qq)%im) then
                call weights(qq)
                if (cfg(qq)%re) Wr(1:np,findloc(colr(1:nr),qq,1)) = wr1(1:np)
                if (cfg(qq)%im) Wi(1:np,findloc(coli(1:ni),qq,1)) = wi1(1:np)
            endif
        end do
        if (need_re) call add_product(np,Pr,nb,Wr,nr,colr)
        if (need_im) call add_product(np,Pi_,nb,Wi,ni,coli)
        np = 0
    end subroutine

    subroutine weights(qq)
        !weights wr1, wi1 of the pairs of the current block for parameter set qq.
        !w is ascending, so occupied-empty pairs always have n occupied, m empty.
        integer, intent(in) :: qq
        integer :: p
        real(dp) :: Ef, g, om, h, h2, r2, d, xm, l1, ls, big, small, cut, x2, g2
        real(dp) :: iw, f, f2, a, b

        Ef = cfg(qq)%ef; g = cfg(qq)%gam; om = cfg(qq)%omg
        g2 = g**2
        cut = zero_cutoff*epsilon(1._dp)
        select case (cfg(qq)%formula)
        case (2)
            do p=1,np
                wr1(p) = -2*g2*lor(pn(p),qq)*lor(pm(p),qq)
            end do
        case (11)
            do p=1,np
                d = (wn(p)-wm(p))**2
                wi1(p) = merge((g2-d)/(d+g2)**2, 0._dp, wn(p) < Ef .and. wm(p) > Ef)
            end do
        case (12)
            do p=1,np
                h = wm(p) - wn(p)
                h2 = h*h
                l1 = lor(pn(p),qq)*lor(pm(p),qq)
                !exact expression (sum of the nm and mn terms)
                ls = lor(pn(p),qq) + lor(pm(p),qq)
                d = max(h,tiny(1._dp)**0.25_dp)
                big = 2*g*(h*l1 - ls/d) + 4*(th(pm(p),qq)-th(pn(p),qq))/(d*d)
                !expansion in h around the middle of the two levels
                xm = 0.5_dp*(wn(p)+wm(p)) - Ef
                x2 = xm*xm
                r2 = 1._dp/(x2 + g2)
                small = 2*g*h*l1 - g*h*r2**3*( (6*x2-2*g2)/3 &
                    + h2*r2**2*(5*x2*x2-10*x2*g2+g2*g2)/5 )
                f = merge(small, big, h2*r2 < 1.0e-3_dp)
                wi1(p) = merge(-f, 0._dp, h > cut*abs(wn(p)+wm(p)))
            end do
        case (101)
            do p=1,np
                wr1(p) = merge(g/(om*((om-wm(p)+wn(p))**2 + g2)), 0._dp, wn(p) <= Ef .and. wm(p) > Ef)
            end do
        case (102)
            do p=1,np
                wi1(p) = merge(g/(om*((om-wm(p)+wn(p))**2 + g2)), 0._dp, wn(p) <= Ef .and. wm(p) > Ef)
            end do
        case (103,104)
            do p=1,np
                h = wn(p) - wm(p)
                iw = h/(h*h + g2)
                f  = iw/((om-h)**2 + g2)
                f2 = iw/((om+h)**2 + g2)
                a = -g*(f + f2)
                b = f2*(om+h) - f*(om-h)
                if (.not. (wn(p) <= Ef .and. wm(p) > Ef .and. abs(h) > cut*abs(wn(p)+wm(p)))) then
                    a = 0._dp
                    b = 0._dp
                endif
                if (cfg(qq)%formula == 103) then
                    wr1(p) = a
                    wi1(p) = b
                else
                    wr1(p) = -(f*(om-h) + f2*(om+h))
                    wi1(p) = g*(f - f2)
                    if (a == 0._dp) then
                        wr1(p) = 0._dp
                        wi1(p) = 0._dp
                    endif
                endif
            end do
        end select
    end subroutine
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

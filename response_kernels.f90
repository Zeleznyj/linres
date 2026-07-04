module response_kernels
!--------------------------------------------------------------------------
!Per-k-point response evaluation kernels (the actual response formulas).
!
!Extracted verbatim from eval_k. These are pure array math (no BLAS/LAPACK/MPI),
!so they can be unit-tested in isolation. eval_k's response_k orchestrates which
!kernel is called and how the result is scaled/distributed.
!--------------------------------------------------------------------------
use constants
use input, only: input_type
use funcs, only: Fermi_Dirac_d1, Fermi_Dirac_d2
implicit none
private
public :: linres_eval, boltzmann2_eval, boltzmann2_surface_eval, inter_eval2, &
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

recursive function boltzmann2_eval(Ef,w,mat1,vmat,T,formula,vdkmat) result(x)
    !--------------------------------------------------------------------------
    !Evaluates second-order Boltzmann formula
    !
    !THe output has units of C^2*Ang^2/(eV)^2*[mat1]
    !--------------------------------------------------------------------------

    real(dp), intent(in) :: Ef
    real(dp), intent(in) :: w(:)
    complex(dp), intent(in) :: mat1(:,:,:)
    complex(dp), intent(in) :: vmat(:,:,:)
    real(dp), intent(in) :: T
    integer, intent(in) :: formula
    complex(dp), intent(in), optional :: vdkmat(:,:,:,:)

    real(dp), allocatable :: x(:,:,:)

    integer :: i,j,k,n,m,n_wann
    real(dp) :: f,kT
    real(dp) :: machine_eps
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
        machine_eps = epsilon(machine_eps)
        if (.not. present(vdkmat) ) then
            stop 'vdkmat must be present for formula 22'
        end if
        do n=1,n_wann
            f = Fermi_Dirac_d1(w(n),Ef,T)
            do i=1,nmat1
                do j=1,3
                    do k=1,3
                        x(i,j,k) = x(i,j,k) + mat1(n,n,i) * vdkmat(n,n,j,k) * f
                        do m=1,n_wann
                            if  (n /= m) then
                               !we have to get rid of degenerate states, otherwise this would diverge
                                if ( abs(w(n)-w(m)) / abs(w(n)+w(m)) > 1000 * machine_eps ) then
                                    x(i,j,k) = x(i,j,k) + mat1(n,n,i) * 2 * dble(vmat(n,m,j)*vmat(m,n,k)) / (w(n)-w(m)) * f
                                end if
                            end if
                        end do
                    end do
                end do
            end do
        end do
    elseif (formula == 23) then
        x = boltzmann2_eval(Ef,w,mat1,vmat,T,21) + boltzmann2_eval(Ef,w,mat1,vmat,T,22,vdkmat)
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

module reference_formulas
!--------------------------------------------------------------------------
!Direct implementation of the first order formulas as plain loops over bands,
!one parameter set at a time. This is the original evaluation routine of linres.
!It is used only by the tests, as the reference for formulas.f90 and
!linres_eval_all.
!--------------------------------------------------------------------------
use constants
use fermi_dirac, only: Fermi_Dirac_d1
implicit none
private
public :: linres_eval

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

end module

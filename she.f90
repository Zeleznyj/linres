program she
use constants
use input
use eval, only: she_inter
implicit none

integer :: i,j,l
real(dp) :: X(3,3,3)
real(dp) :: t1,t2

call read_input(nk,gam,Ef)

call cpu_time(t1)
!output is in hbar*Omega/(A*e), hbar is the unit of spin
X = she_inter(nk,gam,Ef)
call cpu_time(t2)
write(*,*) 'she_inter took:', t2-t1, 's'

!to get proper units we have to divide by 2 to get correct spin and convert A to cm
!then we have result in hbar/e/Omega/cm
X = X * 10**8 /2

do i =1,3
    write(*,*) 'spin_component', i
    do l=1,3
        write(*,*) (X(i,l,j),j=1,3)
    end do
    write(*,*)
end do

end program

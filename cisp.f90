program cisp
use constants
use input
use eval, only: cisp_inter
implicit none

integer :: i,j
real(dp) :: X(3,3)
real(dp) :: t1,t2

call read_input(nk,gam,Ef)

call cpu_time(t1)
X = cisp_inter(nk,gam,Ef)
call cpu_time(t2)
write(*,*) 'cisp_inter took:', t2-t1, 's'

do i =1,3
    write(*,*) (X(i,j),j=1,3)
end do

end program

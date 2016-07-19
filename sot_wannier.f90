
program sot_wannier
use constants
use eval, only: cisp_inter
implicit none

real(dp) :: X(3,3), X2(3,3) 
integer :: i

X = cisp_inter()
do i=1,3
    write(*,*) X(i,1), X(i,2), X(i,3)
end do

X2 = cisp_inter(2,1)
do i=1,3
    write(*,*) X2(i,1), X2(i,2), X2(i,3)
end do
end program



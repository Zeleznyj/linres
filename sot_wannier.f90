
program sot_wannier

use sot_lib, only: read_Hr,  eigen, create_smat,  mat_ele, create_Hk2, create_vk2, cisp_inter_k, random_Hr
implicit none


integer, parameter:: dp=kind(0.d0)
character(len=100) :: Hr_file
integer :: n_wann
integer :: n_r
integer, allocatable :: r_deg(:)
integer, allocatable :: rpts(:,:)
real(dp) :: k(3),k2(3)
complex(dp), allocatable :: Hr(:,:,:)
real(dp) :: gam
real(dp) :: Ef
real(dp) :: X(3,3)
integer :: ind1, ind2

integer :: i,j
real :: t1, t2
real(dp) :: r1,r2


Hr_file="wannier90_hr.dat"

call read_Hr(Hr_file,n_wann,n_r,r_deg,rpts,Hr)

k = [ 1.5_dp, 1.0_dp, -2.0_dp ]
k2 = -k

gam = 0.01_dp
Ef = 11_dp
ind1 = 3
ind2 = 1

call cpu_time(t1)
call  cisp_inter_k(k,r_deg,rpts,Hr,gam,Ef,X)
call cpu_time(t2)
write(*,*) 'sot_inter took ', t2-t1, 's'

do i =1,3
    do j=1,3
        write(*,*) i,j, X(i,j)
    end do
end do
write(*,*)

call  cisp_inter_k(k2,r_deg,rpts,Hr,gam,Ef,X)
do i =1,3
    do j=1,3
        write(*,*) i,j, X(i,j)
    end do
end do





end program



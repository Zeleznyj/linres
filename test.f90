
program sot_wannier
use constants
use input
use read, only: read_Hr, read_structure
use eval_k, only: create_Hk2, eigen, create_vk2, mat_ele
use k_integrate, only: find_recvecs
use eval, only: cisp_inter
implicit none

real(dp) :: k(3), kr(3)
real(dp) :: ks(3),kf(3)
integer :: i,j,l
complex(dp), allocatable :: Hk(:,:), Hk2(:,:)
character(len=100) :: Hr_file
integer :: n_wann
integer :: n_r
integer, allocatable :: r_deg(:)
integer, allocatable :: rpts(:,:)
complex(dp), allocatable :: Hr(:,:,:)
real(dp) ,allocatable :: w(:)
real(dp), allocatable :: evals(:,:)
real(dp) :: latt_vecs(3,3), rec_vecs(3,3)
real(dp) :: vol
complex(dp), allocatable :: vk(:,:,:)
complex(dp), allocatable :: Hele(:,:)


Hr_file="wannier90_hr.dat"

call read_Hr(Hr_file,n_wann,n_r,r_deg,rpts,Hr)
call read_structure(latt_vecs)
call find_recvecs(latt_vecs,rec_vecs,vol)

allocate(evals(n_wann,0:100))

k = [0.234_dp, 7.23_dp, -2.12_dp]
call create_Hk2(r_deg,rpts,Hr,k,Hk)
allocate(Hk2(n_wann,n_wann))
Hk2 = Hk
do j =2,n_wann
    do i=1,j-1
        Hk2(i,j) = conjg(Hk2(j,i))
    end do
end do
call eigen(Hk,w)

call mat_ele(Hk2,Hk,Hele)

do i=1,n_wann
    if (abs(Hele(i,i)-w(i))/abs(w(i)) > 1e-14_dp ) then
        write(*,*) i, Hele(i,i), w(i), abs(Hele(i,i)-w(i))/abs(w(i))
    end if
end do
do i=1,n_wann
    do j =1,n_wann
        if (i /= j .and. abs(Hele(i,j)) > 1e-14_dp ) then
            write(*,*) i,j,Hele(i,j)
        end if
    end do
end do
end program



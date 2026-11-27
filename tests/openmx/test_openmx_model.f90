program test_openmx_model
!--------------------------------------------------------------------------
!Unit tests of openmx_model (run with -i <input.json>, same json as linres):
!   - H(k) Hermitian structure, eigenvalues at a few k (printed)
!   - T2.5 velocity: finite-difference dH/dk vs create_vk (f_type 0,1),
!     and for any f_type: trace of v over each degenerate subspace equals
!     the finite-difference derivative of the band energies (Hellmann-Feynman)
!   - spin: sigma_i sigma_j = delta_ij + i eps_ijk sigma_k, Hermiticity,
!     sum over atom projections = total
!   - vk_dk (f_type 0,1): finite difference of vk
!--------------------------------------------------------------------------
use mpi
use constants
use input, only: read_projs, projs_type, parse_input
use eval_k, only: eigen
use k_integrate, only: find_recvecs
use openmx_model_mod
use json_module
implicit none

type(openmx_model) :: model
type(projs_type) :: projs
type(json_file) :: json
complex(dp), allocatable :: Hk(:,:),Hp(:,:),Hm(:,:),vk(:,:,:),vk2(:,:,:),vkp(:,:,:),vkm(:,:,:)
complex(dp), allocatable :: vk_dk(:,:,:,:),smat(:,:,:),sp(:,:,:),U(:,:),tmp(:,:),ssum(:,:,:)
real(dp), allocatable :: w(:),wp(:),wm(:)
real(dp) :: latt(3,3),rec(3,3),vol,kf(3),k(3),dk,err,errmax,maxv,dkv(3)
integer :: ierr,n,i,j,l,ik,a,g0,g1
logical :: found,have_projs
real(dp), parameter :: kpts(3,4) = reshape([0.0_dp,0.0_dp,0.0_dp, 0.1_dp,0.2_dp,0.3_dp, &
    -3.0_dp/7,-3.0_dp/7,-2.0_dp/7, 0.37_dp,-0.11_dp,0.23_dp],[3,4])
complex(dp) :: delta

call mpi_init(ierr)
call model%init()
n = model%n_orb
call model%get_latt_vecs(latt)
call find_recvecs(latt,rec,vol)

json = parse_input()
call json%info('model.def_projections',found)
have_projs = found
if (have_projs) then
    call read_projs(projs)
    call model%def_projs(projs)
endif

!---------------- eigenvalues ----------------
write(*,*) '=== eigenvalues (eV) at fractional k ==='
do ik=1,size(kpts,2)
    kf = kpts(:,ik)
    k = kf(1)*rec(:,1) + kf(2)*rec(:,2) + kf(3)*rec(:,3)
    call model%create_Hk(k,Hk)
    call eigen(Hk,w)
    write(*,'(A,3F12.8)') ' kfrac =', kf
    write(*,'(4F22.14)') w
end do

!---------------- velocity vs finite differences ----------------
write(*,*) '=== T2.5 velocity ==='
dk = 1e-5_dp
errmax = 0
maxv = 0
do ik=2,size(kpts,2)
    kf = kpts(:,ik)
    k = kf(1)*rec(:,1) + kf(2)*rec(:,2) + kf(3)*rec(:,3)
    call model%create_vk(k,vk)
    maxv = max(maxv,maxval(abs(vk)))
    !Hermiticity of vk
    do j=1,3
        errmax = max(errmax, maxval(abs(vk(:,:,j)-transpose(conjg(vk(:,:,j))))))
    end do
    if (model%f_type /= 2) then
        do j=1,3
            dkv = 0; dkv(j) = dk
            call full_Hk(k+dkv,Hp)
            call full_Hk(k-dkv,Hm)
            err = maxval(abs((Hp-Hm)/(2*dk)/hbar - vk(:,:,j)))
            errmax = max(errmax,err)
        end do
    endif
end do
write(*,'(A,ES10.3,A,ES10.3)') '  max |v - dH/dk/hbar| (incl. Hermiticity) =', errmax, '   max|v| =', maxv
call check(errmax/maxv < 1e-6_dp, 'velocity = dH/dk (f_type 0/1) and Hermitian')

!Hellmann-Feynman over degenerate subspaces, valid for every f_type
errmax = 0
do ik=2,size(kpts,2)
    kf = kpts(:,ik)
    k = kf(1)*rec(:,1) + kf(2)*rec(:,2) + kf(3)*rec(:,3)
    call model%create_Hk(k,Hk)
    call eigen(Hk,w)
    allocate(U(n,n)); U = Hk
    call model%create_vk(k,vk)
    do j=1,3
        dkv = 0; dkv(j) = dk
        call model%create_Hk(k+dkv,Hp); call eigen(Hp,wp)
        call model%create_Hk(k-dkv,Hm); call eigen(Hm,wm)
        tmp = matmul(conjg(transpose(U)),matmul(vk(:,:,j),U))
        g0 = 1
        do while (g0 <= n)
            g1 = g0
            do while (g1 < n)
                if (abs(w(g1+1)-w(g0)) > 1e-6_dp) exit
                g1 = g1 + 1
            end do
            err = abs(sum([(real(tmp(l,l)),l=g0,g1)]) - sum(wp(g0:g1)-wm(g0:g1))/(2*dk)/hbar)
            errmax = max(errmax,err)
            g0 = g1 + 1
        end do
    end do
    deallocate(U)
end do
write(*,'(A,ES10.3)') '  max |Tr_deg v - d(sum eps)/dk/hbar| =', errmax
call check(errmax/maxv < 1e-5_dp, 'intraband velocity (degenerate-subspace traces)')

!---------------- vk_dk ----------------
if (model%f_type /= 2) then
    errmax = 0
    kf = kpts(:,4)
    k = kf(1)*rec(:,1) + kf(2)*rec(:,2) + kf(3)*rec(:,3)
    call model%create_vk_dk(k,vk_dk)
    do j=1,3
        dkv = 0; dkv(j) = dk
        call model%create_vk(k+dkv,vkp)
        call model%create_vk(k-dkv,vkm)
        do i=1,3
            errmax = max(errmax,maxval(abs((vkp(:,:,i)-vkm(:,:,i))/(2*dk)/hbar - vk_dk(:,:,i,j))))
        end do
    end do
    write(*,'(A,ES10.3,A,ES10.3)') '  max |vk_dk - dv/dk/hbar| =', errmax, '  max|vk_dk| =', maxval(abs(vk_dk))
    call check(errmax/maxval(abs(vk_dk)) < 1e-5_dp, 'vk_dk = dv/dk/hbar')
endif

!---------------- spin ----------------
write(*,*) '=== spin operator ==='
call model%create_smat(k,smat)
errmax = 0
do i=1,3
    errmax = max(errmax,maxval(abs(smat(:,:,i)-transpose(conjg(smat(:,:,i))))))
    do j=1,3
        tmp = matmul(smat(:,:,i),smat(:,:,j))
        do l=1,n
            tmp(l,l) = tmp(l,l) - merge(1._dp,0._dp,i==j)
        end do
        do a=1,3
            tmp = tmp - ii*eps(i,j,a)*smat(:,:,a)
        end do
        errmax = max(errmax,maxval(abs(tmp)))
    end do
end do
write(*,'(A,ES10.3)') '  max |sigma_i sigma_j - delta_ij - i eps_ijk sigma_k| =', errmax
call check(errmax < 1e-14_dp, 'Pauli algebra')
if (have_projs) then
    allocate(ssum(n,n,3)); ssum = 0
    do a=1,projs%n_atoms
        call model%create_smat(k,sp,a)
        ssum = ssum + sp
    end do
    errmax = maxval(abs(ssum-smat))
    write(*,'(A,ES10.3)') '  max |sum_a sigma_a - sigma| =', errmax
    call check(errmax < 1e-14_dp, 'projections sum to the total spin')
endif

write(*,*) 'all tests done'
call mpi_finalize(ierr)

contains

subroutine full_Hk(k,H)
    real(dp), intent(in) :: k(3)
    complex(dp), allocatable, intent(out) :: H(:,:)
    integer :: p,q
    call model%create_Hk(k,H)
    do q=2,size(H,1)
        do p=1,q-1
            H(p,q) = conjg(H(q,p))
        end do
    end do
end subroutine

real(dp) function eps(i,j,k)
    integer, intent(in) :: i,j,k
    eps = 0
    if (i==j .or. j==k .or. i==k) return
    eps = real((j-i)*(k-i)*(k-j),dp)/2
end function

subroutine check(ok,msg)
    logical, intent(in) :: ok
    character(*), intent(in) :: msg
    if (ok) then
        write(*,*) '  PASS: ', msg
    else
        write(*,*) '  FAIL: ', msg
    endif
end subroutine

end program

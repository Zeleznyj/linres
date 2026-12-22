program test_nonorth
!--------------------------------------------------------------------------
!The non-orthogonal PAO model (openmx_pao_model) and geneigen on the small
!synthetic models in tests/files/synthetic_pao (python_scripts/openmx_scfout.py
!synthetic --seed 1):
!  - geneigen: C^+ S C = 1, H C = S C E, canonical == cholesky
!  - velocity: diagonal == central finite differences of E_n (all v_type),
!    Hermiticity, invariance under Y -> Y + d S (origin independence)
!  - band curvature == second finite differences of E_n
!  - spin algebra sigma_a sigma_b = delta_ab + i eps_abc sigma_c in the
!    eigenbasis; Mulliken and Loewdin projections sum to the total
!  - L matrices of the real harmonics
!  - decoupling of a nearly linearly dependent orbital
!Run from the repository root (make test).
!--------------------------------------------------------------------------
use mpi
use constants, only: dp, hbar
use test_utils
use input, only: projs_type
use eval_k_helpers, only: geneigen, mat_ele
use openmx_pao_model_mod, only: openmx_pao_model, create_Sk, real_harmonic_lmat
implicit none

character(*), parameter :: dir = 'tests/files/synthetic_pao/'
complex(dp), parameter :: ii = (0._dp,1._dp)
type(openmx_pao_model) :: m
type(projs_type) :: projs
real(dp) :: k(3), h, d(3), maxd, tol
real(dp), allocatable :: w(:), w2(:), wp(:), wm(:), wpp(:), wpm(:), wmp(:), wmm(:), curv(:,:,:)
complex(dp), allocatable :: Hk(:,:), Sk(:,:), C(:,:), C2(:,:), Ssp(:,:), v(:,:,:), v2(:,:,:), ev(:,:)
complex(dp), allocatable :: smat(:,:,:), sp1(:,:,:), sp2(:,:,:), sele(:,:,:), prod(:,:), lmat(:,:,:), Lm(:,:,:)
complex(dp), allocatable :: lele(:,:)
integer :: ierr, npen, ndec, n2, nf, a, b, ic, n, i, l, iv, ip
logical, allocatable :: dec(:)
logical :: ok
character(len=8) :: vtypes(3) = ['full    ', 'centres ', 'dHdk    ']
character(len=8) :: ptypes(2) = ['mulliken', 'lowdin  ']
real(dp) :: eps3(3,3,3)

call mpi_init(ierr)
call init_tests('non-orthogonal PAO model (synthetic models)')

eps3 = 0
eps3(1,2,3) = 1; eps3(2,3,1) = 1; eps3(3,1,2) = 1
eps3(1,3,2) = -1; eps3(3,2,1) = -1; eps3(2,1,3) = -1

call m%init_params(dir//'unit.pao.bin','full','mulliken','canonical',-1._dp,huge(1._dp),quiet=.true.)
nf = m%nf
n2 = m%n_orb
call assert_eq_int(n2, 16, 'unit model: spinor size 16')
k = [0.31_dp, -0.17_dp, 0.42_dp]

!=========== geneigen ===========
call m%create_Hk(k, Hk)
call create_Sk(m, k, Sk, orbital=.true.)
call create_Sk(m, k, Ssp)
call geneigen(Hk, Sk, 1.0e-9_dp, 'canonical', w, C, npen, ndec)
call assert_close_arr_c(matmul(transpose(conjg(C)),matmul(Ssp,C)), eye(n2), 'canonical: C^+ S C = 1', atol=1.0e-12_dp)
call assert_close_arr_c(matmul(Hk,C), matmul(Ssp,C*spread(cmplx(w,0._dp,dp),1,n2)), &
    'canonical: H C = S C E', atol=1.0e-10_dp, rtol=0._dp)
call assert_eq_int(npen+ndec, 0, 'canonical: no penalized directions')
call geneigen(Hk, Sk, 1.0e-9_dp, 'cholesky', w2, C2, npen, ndec)
call assert_close_arr_c(matmul(transpose(conjg(C2)),matmul(Ssp,C2)), eye(n2), 'cholesky: C^+ S C = 1', atol=1.0e-12_dp)
call assert_close_arr_c(matmul(Hk,C2), matmul(Ssp,C2*spread(cmplx(w2,0._dp,dp),1,n2)), &
    'cholesky: H C = S C E', atol=1.0e-10_dp, rtol=0._dp)
call assert_close_arr(w2, w, 'canonical and cholesky eigenvalues agree', rtol=0._dp, atol=1.0e-10_dp)

!=========== velocity ===========
allocate(v(n2,n2,3), v2(n2,n2,3))
do iv = 1, 3
    call velocity_fd(trim(vtypes(iv)))
end do
call origin_independence()

!=========== band curvature ===========
call m%diagonalize(k, w, C)
call m%velocity_ele(k, w, C, v)
allocate(curv(n2,3,3))
call m%band_curvature(k, w, C, v, curv)
!mixed second differences with Richardson extrapolation (error O(h^4));
!for a == b the steps along a and b add, i.e. a second difference with step 2h
h = 3.0e-4_dp
maxd = 0
tol = maxval(abs(curv))*hbar**2
do a = 1, 3
    do b = 1, 3
        wpp = (4*mixed2(a,b,h) - mixed2(a,b,2*h))/3
        do n = 1, n2
            if (.not. nondeg(w,n)) cycle
            maxd = max(maxd, abs(curv(n,a,b)*hbar**2 - wpp(n)))
        end do
    end do
end do
call record_tol(maxd, 2.0e-5_dp*tol, 'band curvature == second finite differences of E_n')

!=========== spin ===========
call m%diagonalize(k, w, C)
call m%create_smat(k, smat)
allocate(sele(n2,n2,3), prod(n2,n2))
do a = 1, 3
    call mat_ele(smat(:,:,a), C, sele(:,:,a))
end do
ok = .true.
do a = 1, 3
    do b = 1, 3
        prod = matmul(sele(:,:,a), sele(:,:,b))
        if (a == b) prod = prod - eye(n2)
        do ic = 1, 3
            prod = prod - ii*eps3(a,b,ic)*sele(:,:,ic)
        end do
        if (maxval(abs(prod)) > 1.0e-10_dp) ok = .false.
    end do
end do
call assert_true(ok, 'spin algebra sigma_a sigma_b = delta_ab + i eps_abc sigma_c (eigenbasis)')

!projections: atom 1 = orbitals 1..4 (+8), atom 2 = orbitals 5..8 (+8)
projs%n_atoms = 2
allocate(projs%n_orbs(2), projs%orbs(8,2))
projs%n_orbs = 8
projs%orbs(:,1) = [1,2,3,4,9,10,11,12]
projs%orbs(:,2) = [5,6,7,8,13,14,15,16]
do ip = 1, 2
    call projection_sum(trim(ptypes(ip)))
end do

!=========== orbital angular momentum ===========
do l = 0, 3
    allocate(Lm(2*l+1,2*l+1,3))
    call real_harmonic_lmat(l, Lm, ok)
    call assert_true(ok, 'real harmonic L matrices: exact, Hermitian, [Li,Lj]=iLk, L^2=l(l+1)')
    if (l == 1) then
        !basis x, y, z: Lz|y> = -i|x>  ->  <x|Lz|y> = -i
        call assert_close_c(Lm(1,2,3), -ii, 'p: <x|Lz|y> = -i', atol=1.0e-12_dp)
        call assert_close_c(Lm(2,3,1), -ii, 'p: <y|Lx|z> = -i', atol=1.0e-12_dp)
        call assert_close_c(Lm(3,1,2), -ii, 'p: <z|Ly|x> = -i', atol=1.0e-12_dp)
    end if
    deallocate(Lm)
end do
call m%create_lmat(k, lmat)
allocate(lele(n2,n2))
call mat_ele(lmat(:,:,3), C, lele)
call assert_close_arr_c(lele, transpose(conjg(lele)), 'L_z eigenbasis matrix Hermitian', atol=1.0e-12_dp)

!=========== decoupling of a nearly linearly dependent orbital ===========
call decoupling()

call finish_tests()
call mpi_finalize(ierr)

contains

subroutine velocity_fd(vt)
    !velocity diagonal vs central finite differences of E_n, Hermiticity
    character(*), intent(in) :: vt
    type(openmx_pao_model) :: mm
    real(dp), allocatable :: w0(:), w1(:), w3(:), w4(:), w5(:)
    complex(dp), allocatable :: C0(:,:), e0(:,:), v0(:,:,:)
    real(dp) :: hh, md
    integer :: aa, nn
    call mm%init_params(dir//'unit.pao.bin',vt,'mulliken','canonical',-1._dp,huge(1._dp),quiet=.true.)
    call mm%diagonalize(k, w0, C0)
    allocate(v0(mm%n_orb,mm%n_orb,3))
    call mm%velocity_ele(k, w0, C0, v0)
    !4-point stencil (error O(h^4)); the synthetic model has large third
    !derivatives, so the 2-point stencil is limited to ~1e-6 eV Ang
    hh = 1.0e-4_dp
    md = 0
    do aa = 1, 3
        call mm%diagonalize(k+hh*unitv(aa), w1, e0)
        call mm%diagonalize(k-hh*unitv(aa), w3, e0)
        call mm%diagonalize(k+2*hh*unitv(aa), w4, e0)
        call mm%diagonalize(k-2*hh*unitv(aa), w5, e0)
        do nn = 1, mm%n_orb
            if (.not. nondeg(w0,nn)) cycle
            md = max(md, abs(dble(v0(nn,nn,aa))*hbar - (8*(w1(nn)-w3(nn)) - (w4(nn)-w5(nn)))/(12*hh)))
        end do
        call assert_close_arr_c(v0(:,:,aa), transpose(conjg(v0(:,:,aa))), &
            'velocity Hermitian, v_type '//vt, rtol=1.0e-12_dp, atol=0._dp)
    end do
    call record_tol(md, 1.0e-8_dp, 'velocity diagonal == finite differences of E_n (eV Ang), v_type '//vt)
end subroutine

subroutine origin_independence()
    !Y -> Y + d S changes no velocity matrix element (|v_nm| compared, the
    !eigenvector phases are arbitrary)
    type(openmx_pao_model) :: mm
    real(dp), allocatable :: w0(:)
    complex(dp), allocatable :: C0(:,:), va(:,:,:), vb(:,:,:)
    real(dp) :: dd(3)
    integer :: aa, nff
    call mm%init_params(dir//'unit.pao.bin','full','mulliken','canonical',-1._dp,huge(1._dp),quiet=.true.)
    nff = mm%nf
    allocate(va(mm%n_orb,mm%n_orb,3), vb(mm%n_orb,mm%n_orb,3))
    call mm%diagonalize(k, w0, C0)
    call mm%velocity_ele(k, w0, C0, va)
    dd = [0.7_dp, -1.3_dp, 2.1_dp]
    do aa = 1, 3
        mm%ftY%Q((aa-1)*nff*nff+1:aa*nff*nff,:) = mm%ftY%Q((aa-1)*nff*nff+1:aa*nff*nff,:) + dd(aa)*mm%ftS%Q
    end do
    mm%c_valid = .false.
    mm%ftY%valid1 = .false.
    call mm%diagonalize(k, w0, C0)
    call mm%velocity_ele(k, w0, C0, vb)
    do aa = 1, 3
        call assert_close_arr_c(cmplx(abs(vb(:,:,aa)),0._dp,dp), cmplx(abs(va(:,:,aa)),0._dp,dp), &
            'velocity invariant under Y -> Y + d S (origin independence)', rtol=1.0e-10_dp, atol=0._dp)
    end do
end subroutine

subroutine projection_sum(pt)
    !atom projections sum to the total spin operator
    character(*), intent(in) :: pt
    type(openmx_pao_model) :: mm
    real(dp), allocatable :: w0(:)
    complex(dp), allocatable :: C0(:,:), s0(:,:,:), s1(:,:,:), s2(:,:,:)
    integer :: aa
    call mm%init_params(dir//'unit.pao.bin','full',pt,'canonical',-1._dp,huge(1._dp),quiet=.true.)
    call mm%def_projs(projs)
    call mm%diagonalize(k, w0, C0)
    call mm%create_smat(k, s0)
    call mm%create_smat(k, s1, 1)
    call mm%create_smat(k, s2, 2)
    do aa = 1, 3
        call assert_close_arr_c(s1(:,:,aa)+s2(:,:,aa), s0(:,:,aa), &
            'projections sum to the total spin, '//pt, atol=1.0e-12_dp)
        call assert_close_arr_c(s1(:,:,aa), transpose(conjg(s1(:,:,aa))), &
            'projected spin Hermitian, '//pt, atol=1.0e-13_dp)
    end do
end subroutine

subroutine decoupling()
    !a nearly linearly dependent orbital (redundant.pao.bin = base.pao.bin plus
    !phi_1 + 1e-6 phi_2) is decoupled; the other states are unchanged
    type(openmx_pao_model) :: mb, mr
    real(dp), allocatable :: wb(:), wr(:)
    complex(dp), allocatable :: Cb(:,:), Cr(:,:), H0(:,:), S0(:,:), vr(:,:,:)
    logical, allocatable :: dc(:)
    integer :: np0, nd0, nn
    logical :: ok0
    call mb%init_params(dir//'base.pao.bin','full','mulliken','canonical',-1._dp,huge(1._dp),quiet=.true.)
    call mr%init_params(dir//'redundant.pao.bin','full','mulliken','canonical',-1._dp,huge(1._dp),quiet=.true.)
    call mb%diagonalize(k, wb, Cb)
    call mr%create_Hk(k, H0)
    call create_Sk(mr, k, S0, orbital=.true.)
    call geneigen(H0, S0, mr%s_cut, 'canonical', wr, Cr, np0, nd0, decoupled=dc)
    call assert_eq_int(nd0, 1, 'redundant orbital: one decoupled direction')
    call assert_eq_int(count(dc), 2, 'redundant orbital: two decoupled states (both spins)')
    call assert_true(all(abs(wr) < huge(1._dp)), 'redundant orbital: finite eigenvalues')
    ok0 = .true.
    do nn = 1, size(wr)
        if (dc(nn)) then
            if (maxval(abs(Cr(:,nn))) /= 0._dp) ok0 = .false.
        end if
    end do
    call assert_true(ok0, 'redundant orbital: decoupled columns of C are zero')
    call assert_close_arr(pack(wr,.not. dc), wb, 'redundant orbital: other eigenvalues == base model', &
        rtol=0._dp, atol=1.0e-6_dp)
    !the model pipeline gives finite velocities for this file
    call mr%diagonalize(k, wr, Cr)
    allocate(vr(size(wr),size(wr),3))
    call mr%velocity_ele(k, wr, Cr, vr)
    call assert_true(all(abs(vr) < huge(1._dp)), 'redundant orbital: finite velocity matrix elements')
end subroutine

function eye(n) result(e)
    integer, intent(in) :: n
    complex(dp) :: e(n,n)
    integer :: j
    e = (0._dp,0._dp)
    do j = 1, n
        e(j,j) = (1._dp,0._dp)
    end do
end function

function mixed2(a1,b1,hh) result(dd)
    !(E(k+h e_a+h e_b) - E(k+h e_a-h e_b) - E(k-h e_a+h e_b) + E(k-h e_a-h e_b)) / (4h^2)
    integer, intent(in) :: a1, b1
    real(dp), intent(in) :: hh
    real(dp), allocatable :: dd(:)
    real(dp), allocatable :: e1(:), e2(:), e3(:), e4(:)
    complex(dp), allocatable :: cc(:,:)
    call m%diagonalize(k+hh*unitv(a1)+hh*unitv(b1), e1, cc)
    call m%diagonalize(k+hh*unitv(a1)-hh*unitv(b1), e2, cc)
    call m%diagonalize(k-hh*unitv(a1)+hh*unitv(b1), e3, cc)
    call m%diagonalize(k-hh*unitv(a1)-hh*unitv(b1), e4, cc)
    dd = (e1 - e2 - e3 + e4)/(4*hh**2)
end function

function unitv(j) result(e)
    integer, intent(in) :: j
    real(dp) :: e(3)
    e = 0; e(j) = 1
end function

logical function nondeg(ww, j)
    !band j is separated from its neighbours by more than 1e-3 eV
    real(dp), intent(in) :: ww(:)
    integer, intent(in) :: j
    nondeg = .true.
    if (j > 1) nondeg = nondeg .and. abs(ww(j)-ww(j-1)) > 1.0e-3_dp
    if (j < size(ww)) nondeg = nondeg .and. abs(ww(j+1)-ww(j)) > 1.0e-3_dp
end function

subroutine record_tol(err, tl, msg)
    real(dp), intent(in) :: err, tl
    character(*), intent(in) :: msg
    call assert_true(err <= tl, msg)
    if (err > tl) write(*,'(a,es12.4,a,es12.4)') '    error=', err, ' tol=', tl
end subroutine

end program

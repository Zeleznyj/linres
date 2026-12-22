module rspace_ft
!--------------------------------------------------------------------------
!Fourier transform of real-space matrices M(R) to k,
!   M(k) = sum_R exp(ik.R) M(R)   (and first/second k-derivatives),
!used by the models that store their matrices on lattice vectors R.
!
!Two ideas make this cheap:
!
!1. Hermiticity. Only one R of each (R,-R) pair is stored:
!   M(k) = C + C^dagger, C = sum_{half} exp(ik.R) Q(R).
!
!2. Partial sums. With R = R1 a1 + R2 a2 + R3 a3 and t_i = k.a_i,
!   C = sum_R3 e^(i t3 R3) [ sum_R2 e^(i t2 R2) [ sum_R1 e^(i t1 R1) Q(R) ] ].
!   The inner sums are kept between calls: the innermost is redone only when
!   t1 changes and the middle one only when t1 or t2 changes. When k runs over
!   a grid with the third index fastest (as in k_integrate), the cost per
!   k-point is that of the sum over R3 only (~N_R^(1/3) instead of N_R terms).
!   For unrelated k-points everything is recomputed, at about the cost of a
!   direct sum, so the caller does not have to know about the caching.
!
!Derivatives are computed from the moments sum_R R_i e^(ik.R) Q(R) (R_i in
!lattice coordinates), transformed to Cartesian at the end.
!--------------------------------------------------------------------------
use constants
implicit none
private
public :: rspace_ft_t

!t_i closer than this are treated as equal; the resulting phase error is
!~1e-13*R, i.e. rounding level
real(dp), parameter :: same_phase = 1.0e-13_dp

type :: rspace_ft_t
    integer :: n = 0                        !matrix dimension
    integer :: nmat = 0                     !number of matrices transformed together
    integer :: nel = 0                      !n*n*nmat
    integer :: nr = 0                       !stored R vectors (half space)
    real(dp) :: latt(3,3) = 0._dp           !lattice vectors as columns
    complex(dp), allocatable :: Q(:,:)      !(nel,nr), sorted by (R3,R2,R1)
    integer, allocatable :: r1(:)           !R1 of each stored R
    integer :: n23 = 0                      !number of distinct (R2,R3)
    integer, allocatable :: r2(:), first1(:)
    integer :: n3 = 0                       !number of distinct R3
    integer, allocatable :: r3(:), first2(:)
    !partial sums
    integer :: nder = -1                    !derivative order the partial sums hold
    logical :: valid1 = .false., valid2 = .false.
    real(dp) :: t1 = 0._dp, t2 = 0._dp
    complex(dp), allocatable :: A(:,:,:)    !(nel,n23,*) moments 1,R1,R1^2
    complex(dp), allocatable :: B(:,:,:)    !(nel,n3,*) moments 1,R1,R2,R1^2,R1R2,R2^2
contains
    procedure :: init => ft_init
    procedure :: transform => ft_transform
    procedure :: ready => ft_ready
end type

contains

logical function ft_ready(self)
    class(rspace_ft_t), intent(in) :: self
    ft_ready = (self%nr > 0)
end function

subroutine ft_init(self,latt,rpts,M,nmat,lower)
    !--------------------------------------------------------------------------
    !Stores the matrices.
    !
    !Args:
    !   latt: lattice vectors as columns
    !   rpts(3,n_r): R vectors in lattice coordinates, any order, no duplicates needed
    !   M(n_r,n*n*nmat): the matrices, R index first
    !   nmat: number of (n,n) matrices stacked in the second index
    !   lower:
    !       .false.: M is given such that M(k) = C + C^dagger with
    !           C = sum_R exp(ik.R) M(R) (e.g. half of the R vectors, with weight
    !           1/2 for R = 0)
    !       .true.: M is the plain sum over all R, and M(k) is defined by the
    !           lower triangle of sum_R exp(ik.R) M(R) (real part on the
    !           diagonal) and its Hermitian conjugate
    !--------------------------------------------------------------------------
    class(rspace_ft_t), intent(inout) :: self
    real(dp), intent(in) :: latt(3,3)
    integer, intent(in) :: rpts(:,:)
    complex(dp), intent(in) :: M(:,:)
    integer, intent(in) :: nmat
    logical, intent(in) :: lower

    integer :: i, j, l, a, b, n, nr_in, el, elt, off, r(3), lo(3), hi(3)
    integer, allocatable :: slot(:,:,:)
    logical, allocatable :: flip(:)
    real(dp) :: w

    nr_in = size(rpts,2)
    self%nmat = nmat
    self%nel = size(M,2)
    n = nint(sqrt(dble(self%nel/nmat)))
    self%n = n
    if (n*n*nmat /= self%nel .or. size(M,1) /= nr_in) stop 'rspace_ft: wrong matrix dimensions'
    self%latt = latt

    !R and -R share a slot; the stored one has R3>0, or R3=0 and R2>0, or
    !R3=R2=0 and R1>=0. (R,M) can be replaced by (-R,M^dagger) in C + C^dagger.
    allocate(flip(nr_in))
    hi = 0
    do i=1,nr_in
        flip(i) = is_negative(rpts(:,i))
        hi = max(hi,abs(rpts(:,i)))
    end do
    lo = -hi
    allocate(slot(lo(1):hi(1),lo(2):hi(2),0:hi(3)))
    slot = 0
    do i=1,nr_in
        r = rpts(:,i)
        if (flip(i)) r = -r
        slot(r(1),r(2),r(3)) = 1
    end do

    self%nr = sum(slot)
    allocate(self%Q(self%nel,self%nr), self%r1(self%nr))
    allocate(self%r2(self%nr), self%first1(self%nr+1), self%r3(self%nr), self%first2(self%nr+1))
    j = 0
    self%n23 = 0
    self%n3 = 0
    do l=0,hi(3)
        if (all(slot(:,:,l) == 0)) cycle
        self%n3 = self%n3 + 1
        self%r3(self%n3) = l
        self%first2(self%n3) = self%n23 + 1
        do b=lo(2),hi(2)
            if (all(slot(:,b,l) == 0)) cycle
            self%n23 = self%n23 + 1
            self%r2(self%n23) = b
            self%first1(self%n23) = j + 1
            do a=lo(1),hi(1)
                if (slot(a,b,l) == 0) cycle
                j = j + 1
                slot(a,b,l) = j
                self%r1(j) = a
            end do
        end do
    end do
    self%first1(self%n23+1) = self%nr + 1
    self%first2(self%n3+1) = self%n23 + 1

    self%Q = (0._dp,0._dp)
    do l=1,nmat
        off = (l-1)*n*n
        do b=1,n
            do a=1,n
                w = 1._dp
                if (lower) then
                    if (a < b) cycle
                    if (a == b) w = 0.5_dp
                endif
                el = off + (b-1)*n + a
                elt = off + (a-1)*n + b
                do i=1,nr_in
                    r = rpts(:,i)
                    if (flip(i)) then
                        j = slot(-r(1),-r(2),-r(3))
                        self%Q(elt,j) = self%Q(elt,j) + w*conjg(M(i,el))
                    else
                        j = slot(r(1),r(2),r(3))
                        self%Q(el,j) = self%Q(el,j) + w*M(i,el)
                    endif
                end do
            end do
        end do
    end do

    self%nder = -1
    self%valid1 = .false.
    self%valid2 = .false.

contains
    logical function is_negative(v)
        integer, intent(in) :: v(3)
        integer :: c
        is_negative = .false.
        do c=3,1,-1
            if (v(c) /= 0) then
                is_negative = (v(c) < 0)
                return
            endif
        end do
    end function
end subroutine

subroutine ft_transform(self,k,nder,res)
    !--------------------------------------------------------------------------
    !Args:
    !   k: k-point, Cartesian
    !   nder: highest derivative needed (0, 1 or 2)
    !Returns:
    !   res(n,n,nmat,nc), full Hermitian matrices:
    !       res(..,1)     = M(k)
    !       res(..,1+a)   = dM/dk_a, a = 1..3                    (nder >= 1)
    !       res(..,4+l)   = d2M/dk_a dk_b, ab = 11,22,33,12,13,23 (nder = 2)
    !--------------------------------------------------------------------------
    class(rspace_ft_t), intent(inout) :: self
    real(dp), intent(in) :: k(3)
    integer, intent(in) :: nder
    complex(dp), intent(out) :: res(:,:,:,:)

    integer, parameter :: ia(6) = [1,2,3,1,1,2], ib(6) = [1,2,3,2,3,3]
    integer, parameter :: ncol(0:2) = [1,4,10], ncolA(0:2) = [1,2,3], ncolB(0:2) = [1,3,6]
    real(dp) :: t(3)
    complex(dp), allocatable :: C(:,:), ph(:,:)
    complex(dp) :: G(10,10)
    integer :: nc, j, l, a, b, i, m, n
    real(dp) :: x

    do j=1,3
        t(j) = dot_product(k,self%latt(:,j))
    end do

    !(re)allocate the partial sums if a higher derivative is requested; the
    !higher order is then kept, since it will be needed at every k
    if (nder > self%nder) then
        if (allocated(self%A)) deallocate(self%A,self%B)
        allocate(self%A(self%nel,self%n23,ncolA(nder)), self%B(self%nel,self%n3,ncolB(nder)))
        self%nder = nder
        self%valid1 = .false.
        self%valid2 = .false.
    endif

    if (self%valid1) self%valid1 = (abs(t(1)-self%t1) < same_phase)
    if (.not. self%valid1) then
        call sum_r1(self,t(1))
        self%t1 = t(1)
        self%valid1 = .true.
        self%valid2 = .false.
    endif
    if (self%valid2) self%valid2 = (abs(t(2)-self%t2) < same_phase)
    if (.not. self%valid2) then
        call sum_r2(self,t(2))
        self%t2 = t(2)
        self%valid2 = .true.
    endif

    !last sum, over R3. Moments: 1 | R1,R2,R3 | 11,22,33,12,13,23
    nc = ncol(nder)
    allocate(C(self%nel,nc), ph(self%n3,3))
    do i=1,self%n3
        x = dble(self%r3(i))
        ph(i,1) = exp(cmplx(0._dp,t(3)*x,dp))
        ph(i,2) = x*ph(i,1)
        ph(i,3) = x*ph(i,2)
    end do
    select case (nder)
    case (0)
        call last(1,1,1,1)
    case (1)
        !moments 1 and R3 are not adjacent columns of the result: G below picks them
        call last(1,1,2,1)          !1, R3
        call last(2,1,1,3)          !R1
        call last(3,1,1,4)          !R2
    case (2)
        call last(1,1,3,1)          !1, R3, R3^2
        call last(2,1,2,4)          !R1, R1R3
        call last(3,1,2,6)          !R2, R2R3
        call last(4,1,1,8)          !R1^2
        call last(5,1,1,9)          !R1R2
        call last(6,1,1,10)         !R2^2
    end select

    !lattice moments -> Cartesian derivatives, as a (nc x nc) matrix G
    G = (0._dp,0._dp)
    G(1,1) = 1._dp
    if (nder == 1) then
        do a=1,3
            G(3,1+a) = ii*self%latt(a,1)
            G(4,1+a) = ii*self%latt(a,2)
            G(2,1+a) = ii*self%latt(a,3)
        end do
    elseif (nder == 2) then
        do a=1,3
            G(4,1+a) = ii*self%latt(a,1)
            G(6,1+a) = ii*self%latt(a,2)
            G(2,1+a) = ii*self%latt(a,3)
        end do
        do l=1,6
            a = ia(l); b = ib(l)
            associate (L1 => self%latt)
            G(8,4+l)  = -L1(a,1)*L1(b,1)
            G(10,4+l) = -L1(a,2)*L1(b,2)
            G(3,4+l)  = -L1(a,3)*L1(b,3)
            G(9,4+l)  = -(L1(a,1)*L1(b,2) + L1(a,2)*L1(b,1))
            G(5,4+l)  = -(L1(a,1)*L1(b,3) + L1(a,3)*L1(b,1))
            G(7,4+l)  = -(L1(a,2)*L1(b,3) + L1(a,3)*L1(b,2))
            end associate
        end do
    endif

    n = self%n
    if (nder == 0) then
        do m=1,self%nmat
            call hermitise(n,C((m-1)*n*n+1,1),res(:,:,m,1))
        end do
    else
        deallocate(ph)
        allocate(ph(self%nel,nc))
        call zgemm('N','N',self%nel,nc,nc,(1._dp,0._dp),C,self%nel,G,10,(0._dp,0._dp),ph,self%nel)
        do j=1,nc
            do m=1,self%nmat
                call hermitise(n,ph((m-1)*n*n+1,j),res(:,:,m,j))
            end do
        end do
    endif

contains
    subroutine last(col,p1,np,out)
        !C(:,out:out+np-1) = B(:,:,col) * ph(:,p1:p1+np-1)
        integer, intent(in) :: col, p1, np, out
        call zgemm('N','N',self%nel,np,self%n3,(1._dp,0._dp),self%B(1,1,col),self%nel, &
            ph(1,p1),self%n3,(0._dp,0._dp),C(1,out),self%nel)
    end subroutine
end subroutine

subroutine hermitise(n,C,M)
    !M = C + C^dagger
    integer, intent(in) :: n
    complex(dp), intent(in) :: C(n,n)
    complex(dp), intent(out) :: M(:,:)
    integer :: i, j
    do j=1,n
        do i=1,j-1
            M(i,j) = C(i,j) + conjg(C(j,i))
            M(j,i) = conjg(M(i,j))
        end do
        M(j,j) = 2._dp*dble(C(j,j))
    end do
end subroutine

subroutine sum_r1(self,t1)
    !innermost sum: A(:,j,p) = sum_{R in (R2,R3)_j} R1^p e^(i t1 R1) Q(R)
    type(rspace_ft_t), intent(inout) :: self
    real(dp), intent(in) :: t1
    complex(dp), allocatable :: ph(:,:), S(:,:)
    integer :: i, j, p, np, i0, len
    real(dp) :: x

    np = self%nder + 1
    allocate(ph(self%nr,np), S(self%nel,np))
    do i=1,self%nr
        x = dble(self%r1(i))
        ph(i,1) = exp(cmplx(0._dp,t1*x,dp))
        do p=2,np
            ph(i,p) = x*ph(i,p-1)
        end do
    end do
    do j=1,self%n23
        i0 = self%first1(j)
        len = self%first1(j+1) - i0
        call zgemm('N','N',self%nel,np,len,(1._dp,0._dp),self%Q(1,i0),self%nel, &
            ph(i0,1),self%nr,(0._dp,0._dp),S,self%nel)
        do p=1,np
            self%A(:,j,p) = S(:,p)
        end do
    end do
end subroutine

subroutine sum_r2(self,t2)
    !middle sum: B(:,j,c) = sum_{R2 in R3_j} (moment c) e^(i t2 R2) A
    type(rspace_ft_t), intent(inout) :: self
    real(dp), intent(in) :: t2
    integer, parameter :: ca(6) = [1,2,1,3,2,1], pw(6) = [0,0,1,0,1,2]
    integer, parameter :: ncolB(0:2) = [1,3,6]
    complex(dp), allocatable :: ph(:,:)
    integer :: i, j, c, i0, len
    real(dp) :: x

    allocate(ph(self%n23,0:2))
    do i=1,self%n23
        x = dble(self%r2(i))
        ph(i,0) = exp(cmplx(0._dp,t2*x,dp))
        ph(i,1) = x*ph(i,0)
        ph(i,2) = x*ph(i,1)
    end do
    do j=1,self%n3
        i0 = self%first2(j)
        len = self%first2(j+1) - i0
        do c=1,ncolB(self%nder)
            call zgemv('N',self%nel,len,(1._dp,0._dp),self%A(1,i0,ca(c)),self%nel, &
                ph(i0,pw(c)),1,(0._dp,0._dp),self%B(1,j,c),1)
        end do
    end do
end subroutine

end module

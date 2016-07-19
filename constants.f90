module constants
implicit none

integer, parameter:: dp=kind(0.d0)
real(dp),  parameter :: pi  = 4 * atan (1.0_dp)
complex(dp), parameter :: ii = dcmplx(0_dp,1_dp)

end module

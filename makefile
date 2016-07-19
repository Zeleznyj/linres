link =  ${MKLROOT}/lib/intel64/libmkl_blas95_lp64.a ${MKLROOT}/lib/intel64/libmkl_lapack95_lp64.a -Wl,--start-group ${MKLROOT}/lib/intel64/libmkl_intel_lp64.a ${MKLROOT}/lib/intel64/libmkl_core.a ${MKLROOT}/lib/intel64/libmkl_sequential.a -Wl,--end-group -lpthread -lm -ldl
compile =  -I${MKLROOT}/include/intel64/lp64 -I${MKLROOT}/include
files = constants.f90 read.f90 eval_k.f90 k_integrate.f90 eval.f90 sot_wannier.f90

sot_wannier.x: ; ifort -o sot_wannier.x $(files) -warn all -check all $(compile) $(link)


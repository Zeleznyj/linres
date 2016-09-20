link =  ${MKLROOT}/lib/intel64/libmkl_blas95_lp64.a ${MKLROOT}/lib/intel64/libmkl_lapack95_lp64.a -Wl,--start-group ${MKLROOT}/lib/intel64/libmkl_intel_lp64.a ${MKLROOT}/lib/intel64/libmkl_core.a ${MKLROOT}/lib/intel64/libmkl_sequential.a ${MKLROOT}/lib/intel64/libmkl_core.a -Wl,--end-group -lpthread -lm -ldl
compile =  -I${MKLROOT}/include/intel64/lp64 -I${MKLROOT}/include
modules = constants.f90 input.f90 read.f90 eval_k.f90 k_integrate.f90

comp_para =  -I${MKLROOT}/include/intel64/lp64 -I${MKLROOT}/include

test.x: ; mpif90 -o test.x $(modules) test.f90 -warn all -check all -traceback $(compile) $(link)
linres.x: ; mpif90 -o linres.x $(modules) linres.f90 -warn all -check all -traceback $(compile) $(link)
she.x: ;  mpif90 -o she.x $(modules) she.f90 -warn all -check all -traceback $(compile) $(link)



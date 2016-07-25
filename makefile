link =  ${MKLROOT}/lib/intel64/libmkl_blas95_lp64.a ${MKLROOT}/lib/intel64/libmkl_lapack95_lp64.a -Wl,--start-group ${MKLROOT}/lib/intel64/libmkl_intel_lp64.a ${MKLROOT}/lib/intel64/libmkl_core.a ${MKLROOT}/lib/intel64/libmkl_sequential.a -Wl,--end-group -lpthread -lm -ldl
compile =  -I${MKLROOT}/include/intel64/lp64 -I${MKLROOT}/include
modules = input.f90 constants.f90 read.f90 eval_k.f90 k_integrate.f90 eval.f90

link_para =  ${MKLROOT}/lib/intel64/libmkl_blas95_lp64.a ${MKLROOT}/lib/intel64/libmkl_lapack95_lp64.a -Wl,--start-group ${MKLROOT}/lib/intel64/libmkl_intel_lp64.a ${MKLROOT}/lib/intel64/libmkl_core.a ${MKLROOT}/lib/intel64/libmkl_intel_thread.a -Wl,--end-group -lpthread -lm -ldl

comp_para =  -qopenmp -I${MKLROOT}/include/intel64/lp64 -I${MKLROOT}/include

test.x: ; ifort -o test.x $(modules) test.f90 -warn all -check all $(compile) $(link)
cisp.x: ; ifort -o cisp.x $(modules) cisp.f90 -warn all -check all $(compile) $(link)
she.x: ;  ifort -o she.x $(modules) she.f90 -warn all -check all -traceback $(compile) $(link)



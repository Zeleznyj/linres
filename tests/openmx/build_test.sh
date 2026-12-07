#!/bin/bash
# Builds test_openmx_model.x against the objects of a FoBiS release build of linres.
set -e
cd "$(dirname "$0")"
top=../..
mpiifort -O2 -I$top/mod -I$top/json-fortran/lib/mod -I${MKLROOT}/include/intel64/lp64 \
    -o test_openmx_model.x test_openmx_model.f90 \
    $(ls $top/obj/*.o | grep -v linres.o) $top/json-fortran/lib/libjsonfortran.a \
    ${MKLROOT}/lib/intel64/libmkl_blas95_lp64.a ${MKLROOT}/lib/intel64/libmkl_lapack95_lp64.a \
    -Wl,--start-group ${MKLROOT}/lib/intel64/libmkl_intel_lp64.a ${MKLROOT}/lib/intel64/libmkl_core.a \
    ${MKLROOT}/lib/intel64/libmkl_sequential.a -Wl,--end-group -lpthread -lm -ldl

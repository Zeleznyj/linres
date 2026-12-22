SHELL = /bin/sh
#--------------------------------------------------------------------------
# Intel oneAPI build (ifx / mpiifx, oneAPI 2025.x).
#
# ifort was removed from oneAPI in 2025; this uses the LLVM-based ifx and
# the Intel MPI wrapper mpiifx. Source the oneAPI environment first so that
# MKLROOT is set and mpiifx is on PATH:
#
#   source /opt/intel/oneapi/setvars.sh
#   git submodule update --init json-fortran     # one-off
#   make                  # release (-O3)
#   make DEBUG=1          # checks + traceback
#   make DEBUG=2          # -O3 + optimization report
#
# json-fortran is built automatically from the submodule with the same
# compiler (Fortran .mod files are not portable between compilers).
#--------------------------------------------------------------------------

f90comp = mpiifx
# serial compiler used for json-fortran
fc = ifx

ifndef MKLROOT
    $(error MKLROOT is not set - run 'source /opt/intel/oneapi/setvars.sh' first)
endif

# oneAPI layout: libraries in $(MKLROOT)/lib, blas95/lapack95 modules in
# $(MKLROOT)/include/mkl/intel64/lp64 (older MKL used lib/intel64 and
# include/intel64/lp64; both are searched).
mkl_lib = $(firstword $(wildcard $(MKLROOT)/lib/intel64) $(MKLROOT)/lib)
mkl_mod = $(firstword $(wildcard $(MKLROOT)/include/mkl/intel64/lp64) $(MKLROOT)/include/intel64/lp64)

jf_dir = json-fortran/build_ifx
jf_lib = $(jf_dir)/libjsonfortran.a

link = $(mkl_lib)/libmkl_blas95_lp64.a $(mkl_lib)/libmkl_lapack95_lp64.a \
       -Wl,--start-group $(mkl_lib)/libmkl_intel_lp64.a $(mkl_lib)/libmkl_sequential.a \
       $(mkl_lib)/libmkl_core.a -Wl,--end-group -lpthread -lm -ldl $(jf_lib)
compile = -I$(mkl_mod) -I$(MKLROOT)/include -I$(jf_dir)

objects = constants.o quantity_specs.o formula_specs.o eval_k_helpers.o input.o \
          funcs.o linres_formulas.o response_kernels.o k_integrate.o k_adaptive.o rspace_ft.o generic_model.o wann_model.o \
          tb_model.o fplo_model.o openmx_model.o openmx_pao_model.o Rashba_model.o quantity_ops.o eval_k.o \
          response.o bands.o k_resolved.o

DEBUG ?= 0
ifeq ($(DEBUG),1)
    opt = -O0 -g -traceback -warn all -check all -debug extended -gen-interfaces -warn interfaces
else ifeq ($(DEBUG),0)
    opt = -O3
else ifeq ($(DEBUG),2)
    opt = -O3 -qopt-report=3
endif

all: linres.x

linres.x: $(objects) linres.o
	$(f90comp) -o linres.x $(objects) linres.o $(opt) $(link)

mag_moms.x: $(objects) mag_moms.o
	$(f90comp) -o mag_moms.x $(objects) mag_moms.o $(opt) $(link)

# every module needs json-fortran's .mod files to exist first
$(objects) linres.o mag_moms.o: $(jf_lib)

%.o: %.f90
	$(f90comp) -c $< $(compile) $(opt)

#--------------------------------------------------------------------------
# json-fortran (from the git submodule)
#--------------------------------------------------------------------------
jf_src = json_kinds json_parameters json_string_utilities json_value_module \
         json_file_module json_module

$(jf_lib):
	@test -f json-fortran/src/json_module.F90 || \
	  { echo "json-fortran submodule missing: run 'git submodule update --init json-fortran'"; exit 1; }
	mkdir -p $(jf_dir)
	cd $(jf_dir) && for f in $(jf_src); do \
	  $(fc) -fpp -O2 -I../src -c ../src/$$f.F90 || exit 1; done && \
	  ar rcs libjsonfortran.a $(addsuffix .o,$(jf_src))

#--------------------------------------------------------------------------
# Unit tests (tests/unit/), same as in makefile.gfortran.
# `make test` builds and runs them; use DEBUG=1 for bounds-checked runs.
#--------------------------------------------------------------------------
test_support = tests/unit/test_utils.o tests/unit/reference_formulas.o tests/unit/mock_model.o
UNIT_TESTS = test_specs test_params test_funcs test_linalg test_kernels test_operator_build test_pipeline test_nonorth test_fast test_adaptive

tests/unit/%.o: tests/unit/%.f90 $(objects)
	$(f90comp) -c $< -o $@ $(compile) $(opt) -I. -module tests/unit

test_%.x: $(objects) $(test_support) tests/unit/test_%.o
	$(f90comp) -o $@ $(objects) $(test_support) tests/unit/test_$*.o $(opt) $(link)

.PHONY: tests-build test
tests-build: $(addsuffix .x,$(UNIT_TESTS))

test: tests-build
	@fail=0; for t in $(UNIT_TESTS); do echo "--- $$t ---"; ./$$t.x || fail=1; done; \
	 if [ $$fail -eq 0 ]; then echo "ALL UNIT TESTS PASSED"; else echo "SOME UNIT TESTS FAILED"; exit 1; fi

.PHONY: all clean distclean
clean:
	rm -f *.o *.mod *.smod *.x *.optrpt tests/unit/*.o tests/unit/*.mod

distclean: clean
	rm -rf $(jf_dir)

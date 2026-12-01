#!/bin/bash
#--------------------------------------------------------------------------
# Build and run the Fortran unit tests with the local gfortran toolchain.
# Uses DEBUG=1 (bounds checking + backtrace) — high value for the numeric
# assertions, negligible cost for these tiny fixtures. Exits nonzero on any
# failure (each driver calls `error stop 1`).
#
#   ./tests/run_unit_tests.sh
#--------------------------------------------------------------------------
set -uo pipefail
cd "$(dirname "$0")/.."
exec make -f makefile.gfortran DEBUG=1 test

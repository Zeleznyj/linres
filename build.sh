#!/bin/bash
# Build with FoBiS. FoBiS does not expand environment variables in flags, so
# the MKL path in fobos ($mkl) is set here from $MKLROOT (oneAPI setvars.sh).

if [ -n "$MKLROOT" ]; then
    sed -i "s|^\$mkl = .*$|\$mkl = $MKLROOT|" fobos
fi

FoBiS.py build "$@"

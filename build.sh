#!/bin/bash

sed "s|\${MKLROOT}=.*$|\${MKLROOT}=$MKLROOT|" -i fobos

FoBiS.py build "$@"

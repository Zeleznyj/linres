#!/usr/bin/env python3
"""max|a-b| / max|b| of the result numbers of two linres outputs; exit 1 above tol.

Usage: compare_pair.py out_a out_b [tol]
"""
import sys

import numpy as np


def numbers(fname):
    lines = open(fname, errors='ignore').read().split('\n')
    start = next(i for i, l in enumerate(lines) if 'in units' in l)
    out = []
    for l in lines[start:]:
        if 'Input parameters' in l:
            break
        try:
            out += [float(x) for x in l.split()]
        except ValueError:
            pass
    return np.array(out)


a, b = numbers(sys.argv[1]), numbers(sys.argv[2])
tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-8
if len(a) != len(b) or len(a) == 0:
    print(f'{sys.argv[1]} vs {sys.argv[2]}: different number of values ({len(a)} vs {len(b)})  FAILED')
    sys.exit(1)
rel = np.abs(a - b).max() / np.abs(b).max()
ok = rel < tol
print(f'{sys.argv[1]:28s} vs {sys.argv[2]:28s} n={len(a):5d} max|d|/max|ref| = {rel:.1e}  {"OK" if ok else "FAILED"}')
sys.exit(0 if ok else 1)

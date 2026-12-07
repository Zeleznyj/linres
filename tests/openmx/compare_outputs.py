#!/usr/bin/env python3
"""Compare linres result tensors between two test-output directories (Python 3).

The bundled check_results.py is Python 2 only. This compares the numbers printed
in the result blocks (from the units line up to 'Input parameters') and reports
max|diff| / max|ref| per file.

Usage: compare_outputs.py <outdir> <refdir>      e.g. test_run out_ref_openmx
"""
import os
import sys

import numpy as np


def numbers(fname):
    lines = open(fname, errors='ignore').read().split('\n')
    start = next((i for i, l in enumerate(lines) if 'in units' in l), 0)
    out = []
    for l in lines[start:]:
        if 'Input parameters' in l:
            break
        try:
            out += [float(x) for x in l.split()]
        except ValueError:
            pass
    return np.array(out)


def main():
    out, ref = sys.argv[1], sys.argv[2]
    bad = 0
    for sub in sorted(os.listdir(ref)):
        for f in sorted(os.listdir(os.path.join(ref, sub))):
            if f.endswith('.spec') or 'k_resolved' in f:
                continue
            fo, fr = os.path.join(out, sub, f), os.path.join(ref, sub, f)
            if not os.path.exists(fo):
                print(f'{sub:7s} {f:24s} MISSING'); bad += 1; continue
            x, y = numbers(fo), numbers(fr)
            if len(x) != len(y) or len(y) == 0:
                print(f'{sub:7s} {f:24s} different number of values ({len(x)} vs {len(y)})'); bad += 1; continue
            rel = np.abs(x - y).max() / np.abs(y).max()
            flag = 'OK' if rel < 1e-6 else '!!! CHECK !!!'
            print(f'{sub:7s} {f:24s} n={len(x):6d}  max|d|/max|ref| = {rel:.1e}  {flag}')
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()

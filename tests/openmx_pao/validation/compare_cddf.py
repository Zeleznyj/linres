#!/usr/bin/env python3
"""Compare linres formulas 101/102 (optical conductivity, openmx_pao) with OpenMX CDDF.

Usage: compare_cddf.py linres_out System.cd_re [System.cd_im]

linres prints 1/(Ohm cm), OpenMX S/m (= 1/(Ohm m)); the OpenMX values are divided
by 100. For each omega of the linres run, the OpenMX value at the nearest energy grid
point is printed next to the linres one (xx, yy, zz, xy), and the ratio of the traces.
"""
import sys

import numpy as np

from parse_linres import read_linres

unit, res = read_linres(sys.argv[1])
assert 'Ohm*cm' in unit, unit
cd = {101: np.loadtxt(sys.argv[2])}
if len(sys.argv) > 3:
    cd[102] = np.loadtxt(sys.argv[3])
comp = {'xx': (0, 0, 1), 'yy': (1, 1, 5), 'zz': (2, 2, 9), 'xy': (0, 1, 2)}
for (gamma, fermi, formula, omega), t in sorted(res.items(), key=lambda x: tuple(map(str, x[0]))):
    if formula not in cd or omega is None:
        continue
    d = cd[formula]
    row = d[np.argmin(np.abs(d[:, 0] - omega))]
    print(f'formula {formula}  gamma {gamma}  E_F {fermi}  omega {omega:.4f} (OpenMX grid {row[0]:.4f})')
    for c, (i, j, col) in comp.items():
        print(f'   {c}: linres {t[i, j]:14.4f}   OpenMX {row[col] / 100:14.4f}')
    tr_l, tr_o = np.trace(t) / 3, row[10] / 100
    print(f'   trace/3 ratio linres/OpenMX = {tr_l / tr_o if tr_o else float("nan"):.4f}')

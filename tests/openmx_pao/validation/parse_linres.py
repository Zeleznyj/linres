"""Parser of linres response output: {(gamma, fermi, formula, omega): 3x3 (or flat) array}."""
import numpy as np


def read_linres(fname):
    lines = open(fname, errors='ignore').read().split('\n')
    start = next(i for i, l in enumerate(lines) if 'in units' in l)
    unit = lines[start].split('in units of')[-1].strip()
    res, cur, key = {}, [], None
    gamma = fermi = formula = omega = None

    def flush():
        if key is not None and cur:
            res[key] = np.array(cur)

    for l in lines[start + 1:]:
        t = l.split()
        if 'Input parameters' in l:
            break
        if l.strip().startswith('Gamma:'):
            gamma = float(t[-1])
        elif l.strip().startswith('fermi level:'):
            fermi = float(t[-1])
        elif l.strip().startswith('Formula:'):
            formula, omega = int(t[-1]), None
        elif l.strip().startswith('Omega:'):
            omega = float(t[-1])
        else:
            try:
                row = [float(x) for x in t]
            except ValueError:
                row = []
            if row:
                k = (gamma, fermi, formula, omega)
                if k != key:
                    flush()
                    key, cur = k, []
                cur.append(row)
                continue
        flush()
        key, cur = None, []
    flush()
    return unit, res

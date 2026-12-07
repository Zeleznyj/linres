#!/usr/bin/env python3
"""Helpers for the OpenMX closest-Wannier-function (CWF) model in linres.

Independent Python reader for the binary filename.CWF.Hop of OpenMX 4.0
(non-collinear), used to
  * generate the "model" part of a linres json input (lattice and positions
    from the file and the OpenMX .out, Fermi level, def_projections),
  * check the file (Hermiticity, comparison with .CWF.Dis_vs_H),
  * compute reference eigenvalues at arbitrary k.

Conventions (same as openmx_model.f90):
  Hop(R)(i,j) = <w_i,0|H|w_j,R>, H(k) = sum_R exp(2 pi i k_frac.R) Hop(R),
  R = n - (N-1)//2 per direction, energies in Hartree in the file.

Usage:
  openmx_cwf.py info  Pt.CWF.Hop
  openmx_cwf.py json  Pt.CWF.Hop --out Pt.out [--f-type 2] > model.json
  openmx_cwf.py check Pt.CWF.Hop [--dis Pt.CWF.Dis_vs_H]
  openmx_cwf.py eig   Pt.CWF.Hop --k 0 0 0 [--out Pt.out]
  openmx_cwf.py truncate Pt.CWF.Hop small.CWF.Hop --ncell 5 5 5
"""
import argparse
import json
import re
import sys

import numpy as np

# unit conversions as defined in OpenMX (openmx_common.h)
HARTREE = 27.2113845  # eV
BOHR = 0.529177249  # Ang


def read_hop(fname):
    """Read a .CWF.Hop file. Returns a dict, H in Hartree with shape (nr, n, n)."""
    with open(fname, 'rb') as f:
        data = f.read()
    hdr = np.frombuffer(data, dtype='<i4', count=6)
    natom, spin, n1, n2, n3, n = (int(x) for x in hdr)
    off = 24
    num = np.frombuffer(data, dtype='<i4', count=natom, offset=off).astype(int)
    off += 4 * natom
    tv = np.frombuffer(data, dtype='<f8', count=9, offset=off).reshape(3, 3).copy()
    off += 72
    nr = n1 * n2 * n3
    expected = off + 16 * n * n * nr
    if len(data) != expected:
        raise ValueError(f'{fname}: size {len(data)} != expected {expected}')
    raw = np.frombuffer(data, dtype='<c16', count=n * n * nr, offset=off)
    # C storage Hop[j*N+i] = element (i,j) -> reshape (j,i) and transpose
    H = raw.reshape(nr, n, n).transpose(0, 2, 1).copy()
    R = np.array([[l1 - (n1 - 1) // 2, l2 - (n2 - 1) // 2, l3 - (n3 - 1) // 2]
                  for l1 in range(n1) for l2 in range(n2) for l3 in range(n3)])
    return dict(natom=natom, spin=spin, ncell=(n1, n2, n3), n=n, num_cwfs=num,
                tv=tv, R=R, H=H)


def parse_out(fname):
    """Chemical potential (Hartree), final positions (Ang) and species from an OpenMX .out."""
    txt = open(fname, errors='ignore').read()
    m = re.findall(r'Chemical Potential \(Hartree\)\s*=\s*([-+0-9.Ee]+)', txt)
    chemp = float(m[-1]) if m else None
    blocks = re.findall(r'<coordinates\.forces\s*\n\s*(\d+)\s*\n(.*?)coordinates\.forces>', txt, re.S)
    pos, spec = None, None
    if blocks:
        nat, body = blocks[-1]
        rows = [l.split() for l in body.strip().split('\n')][:int(nat)]
        spec = [r[1] for r in rows]
        pos = np.array([[float(x) for x in r[2:5]] for r in rows])
    return dict(chemp=chemp, positions=pos, species=spec)


def hk(hop, kfrac):
    """H(k) in eV for fractional k (units of the reciprocal lattice vectors)."""
    ph = np.exp(2j * np.pi * hop['R'] @ np.asarray(kfrac, float))
    return np.einsum('r,rij->ij', ph, hop['H']) * HARTREE


def orbital_labels(hop):
    """(atom, spin) per CWF for AO guiding: per atom N up then N down."""
    lab = []
    for a, nc in enumerate(hop['num_cwfs']):
        for i in range(nc):
            lab.append((a + 1, 'up' if i < nc // 2 else 'dn'))
    return lab


def def_projections(hop):
    """1-based orbital lists per atom, as needed for model.def_projections."""
    out, o = [], 1
    for nc in hop['num_cwfs']:
        out.append(list(range(o, o + nc)))
        o += nc
    return out


def write_hop(hop, fname):
    """Write a .CWF.Hop file in the OpenMX 4.0 binary format."""
    n1, n2, n3 = hop['ncell']
    with open(fname, 'wb') as f:
        np.array([hop['natom'], hop['spin'], n1, n2, n3, hop['n']], dtype='<i4').tofile(f)
        np.asarray(hop['num_cwfs'], dtype='<i4').tofile(f)
        np.asarray(hop['tv'], dtype='<f8').tofile(f)
        np.ascontiguousarray(hop['H'].transpose(0, 2, 1), dtype='<c16').tofile(f)


def cmd_truncate(a):
    """Keep only the central N1xN2xN3 cells (odd N), e.g. for small test files."""
    hop = read_hop(a.hop)
    nc = a.ncell
    if any(x % 2 == 0 for x in nc) or any(x > y for x, y in zip(nc, hop['ncell'])):
        sys.exit('ncell must be odd and not larger than the original box')
    half = [(x - 1) // 2 for x in nc]
    keep = np.all(np.abs(hop['R']) <= half, axis=1)
    # the R order (l1 slowest, l3 fastest) is preserved by boolean selection
    new = dict(hop, ncell=tuple(nc), H=hop['H'][keep], R=hop['R'][keep])
    write_hop(new, a.new)
    print(f'wrote {a.new}: box {tuple(nc)}, {keep.sum()} R vectors')


def cmd_info(a):
    hop = read_hop(a.hop)
    print('atoms        ', hop['natom'])
    print('SpinP_switch ', hop['spin'])
    print('R-box        ', hop['ncell'])
    print('TNum_CWFs    ', hop['n'])
    print('Num_CWFs     ', list(hop['num_cwfs']))
    print('tv (Ang, rows a1..a3)')
    print(hop['tv'] * BOHR)
    H0 = hop['H'][np.all(hop['R'] == 0, axis=1)][0] * HARTREE
    print('onsite energies (eV):', np.round(np.real(np.diag(H0)), 4))
    print('max |H(R)| (eV) vs |R|_max:')
    rmax = np.abs(hop['R']).max(axis=1)
    for r in range(rmax.max() + 1):
        print(f'  {r}: {np.abs(hop["H"][rmax == r]).max() * HARTREE:.3e}')


def cmd_json(a):
    hop = read_hop(a.hop)
    model = {'model_type': 'openmx',
             'openmx': {'hop_file': a.hop, 'f_type': a.f_type, 'guiding': 'AO'},
             'def_projections': def_projections(hop)}
    if a.out:
        o = parse_out(a.out)
        if o['chemp'] is not None:
            model['openmx']['fermi'] = o['chemp'] * HARTREE
        if o['positions'] is not None:
            if len(o['positions']) != hop['natom']:
                sys.exit('number of atoms in .out and .CWF.Hop differ')
            model['openmx']['positions'] = o['positions'].tolist()
            model['openmx']['positions_unit'] = 'ang'
    elif a.f_type != 0:
        sys.exit('--out is needed for the positions when f_type != 0')
    print(json.dumps({'model': model}, indent=2))


def cmd_check(a):
    hop = read_hop(a.hop)
    H, R = hop['H'], hop['R']
    # T2.2 Hermiticity: H(-R) = H(R)^dagger
    idx = {tuple(r): i for i, r in enumerate(R)}
    err, nmiss = 0.0, 0
    for i, r in enumerate(R):
        j = idx.get(tuple(-r))
        if j is None:
            nmiss += 1
            continue
        err = max(err, np.abs(H[j] - H[i].conj().T).max())
    print(f'T2.2 Hermiticity: max |H(-R) - H(R)^+| = {err * HARTREE:.3e} eV '
          f'({nmiss} R without -R partner)')
    if a.dis:
        # T2.3: compare with .CWF.Dis_vs_H (GA GB l1 l2 l3 i j dist |t|)
        d = np.loadtxt(a.dis, comments='#')
        offs = np.concatenate([[0], np.cumsum(hop['num_cwfs'])])
        lat = hop['tv'] * BOHR
        pos = None
        if a.out:
            pos = parse_out(a.out)['positions']
        emax, dmax = 0.0, 0.0
        for row in d:
            GA, GB, l1, l2, l3, i, j = (int(x) for x in row[:7])
            ri = idx[(l1, l2, l3)]
            t = abs(H[ri, offs[GA - 1] + i, offs[GB - 1] + j]) * HARTREE
            emax = max(emax, abs(t - row[8]))
            if pos is not None:
                dist = np.linalg.norm(pos[GB - 1] + np.array([l1, l2, l3]) @ lat - pos[GA - 1])
                dmax = max(dmax, abs(dist - row[7]))
        print(f'T2.3 Dis_vs_H: {len(d)} rows, max ||H|(eV) - file| = {emax:.3e}'
              + (f', max |distance - file| = {dmax:.3e} Ang' if pos is not None else ''))


def cmd_eig(a):
    hop = read_hop(a.hop)
    w = np.linalg.eigvalsh(hk(hop, a.k))
    if a.out:
        w -= parse_out(a.out)['chemp'] * HARTREE
    if a.hartree:
        w = w / HARTREE
    for i, x in enumerate(w):
        print(f'{i:3d} {x:20.12f}')


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = p.add_subparsers(dest='cmd', required=True)
    s = sp.add_parser('info')
    s.add_argument('hop')
    s.set_defaults(func=cmd_info)
    s = sp.add_parser('json')
    s.add_argument('hop')
    s.add_argument('--out', help='OpenMX .out (Fermi level and positions)')
    s.add_argument('--f-type', type=int, default=2)
    s.set_defaults(func=cmd_json)
    s = sp.add_parser('check')
    s.add_argument('hop')
    s.add_argument('--dis', help='.CWF.Dis_vs_H file')
    s.add_argument('--out', help='OpenMX .out (to check distances)')
    s.set_defaults(func=cmd_check)
    s = sp.add_parser('eig')
    s.add_argument('hop')
    s.add_argument('--k', nargs=3, type=float, required=True, help='fractional k')
    s.add_argument('--out', help='OpenMX .out; if given, energies relative to E_F')
    s.add_argument('--hartree', action='store_true', help='print in Hartree')
    s.set_defaults(func=cmd_eig)
    s = sp.add_parser('truncate')
    s.add_argument('hop')
    s.add_argument('new')
    s.add_argument('--ncell', nargs=3, type=int, required=True)
    s.set_defaults(func=cmd_truncate)
    a = p.parse_args()
    a.func(a)


if __name__ == '__main__':
    main()

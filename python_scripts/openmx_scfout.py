#!/usr/bin/env python3
"""Converter from the OpenMX .scfout file to the linres non-orthogonal PAO model.

Reads System.Name.scfout written by OpenMX 3.9 / 4.0 with `HS.fileout on`
(file format version 3, see read_scfout.c / SCF2File.c of the OpenMX source)
and writes System.pao.bin, read by openmx_pao_model.f90 (model_type
"openmx_pao").

Conventions (see docs/openmx/openmx_pao_model.md):
  basis orbital i in cell R: phi_iR(r) = phi_i(r - tau_i - R)
  H_ij(R) = <phi_i0|H|phi_jR>, S_ij(R) = <phi_i0|phi_jR>,
  X^a_ij(R) = <phi_i0| r_a |phi_jR> (common origin),
  Y^a(R) = X^a(R) - 1/2 R_a S(R)  (bond-centred, Y(-R) = Y(R)^dagger),
  M(k) = sum_R exp(i k.R) M(R).
  Spinor basis: all n_orb orbitals up (OpenMX order), then all n_orb down.
  Orbital order within an atom (OpenMX): l = 0..lmax, then multiplicity, then
  m with the real harmonics
     p: x, y, z
     d: 3z^2-r^2, x^2-y^2, xy, xz, yz
     f: z(5z^2-3r^2), x(5z^2-r^2), y(5z^2-r^2), z(x^2-y^2), xyz,
        x(x^2-3y^2), y(3x^2-y^2)
  (Set_Orbitals_Grid.c / AngularF.c), all with positive prefactors.
  Units in the output: eV, Angstrom.

Usage:
  openmx_scfout.py convert   System.scfout [-o System.pao.bin] [--input System.dat] [--basis Pt:s2p2d2f1]
  openmx_scfout.py check     System.scfout
  openmx_scfout.py info      System.scfout|System.pao.bin
  openmx_scfout.py eig       System.scfout|System.pao.bin k1 k2 k3
  openmx_scfout.py json      System.pao.bin
  openmx_scfout.py hr        System.pao.bin out_hr.dat
  openmx_scfout.py synthetic --out-dir DIR [--seed N]
"""
import argparse
import json
import re
import sys

import numpy as np

# unit conversions as defined in OpenMX (openmx_common.h)
HARTREE = 27.2113845  # eV
BOHR = 0.529177249  # Ang
# OpenMX 3.9 / 4.0: #define Threshold_OLP_Eigen 1.0e-9 (openmx_common.h); not an input key
S_CUT_OPENMX = 1.0e-9
SCFOUT_VERSION = 3
MAX_LINE_SIZE = 256
MAGIC = b'LINRES_PAO_V1'.ljust(16)
L_LETTERS = 'spdfg'


# ----------------------------------------------------------------------------
# reading the .scfout file
# ----------------------------------------------------------------------------

class _Reader:
    def __init__(self, data, endian):
        self.data, self.off, self.e = data, 0, endian

    def ints(self, n):
        v = np.frombuffer(self.data, dtype=self.e + 'i4', count=n, offset=self.off)
        self.off += 4 * n
        return v.astype(int)

    def doubles(self, n):
        v = np.frombuffer(self.data, dtype=self.e + 'f8', count=n, offset=self.off)
        self.off += 8 * n
        return v.astype(float)


def read_scfout(fname):
    """Read a .scfout file (format version 3, OpenMX 3.9 / 4.0).

    Returns a dict with the raw OpenMX data (Hartree, Bohr). Atom indices are
    0-based in the returned arrays (natn is converted). The sparse blocks are
    lists over atoms of lists over neighbours of (TNO1, TNO2) arrays.
    """
    with open(fname, 'rb') as f:
        data = f.read()
    endian = '<'
    i_vec = np.frombuffer(data, dtype='<i4', count=6)
    if i_vec[1] < 0 or i_vec[1] > SCFOUT_VERSION * 4 + 3:
        endian = '>'
        i_vec = np.frombuffer(data, dtype='>i4', count=6)
        if i_vec[1] < 0 or i_vec[1] > SCFOUT_VERSION * 4 + 3:
            raise ValueError(f'{fname}: cannot determine the endianness / not a .scfout file')
    rd = _Reader(data, endian)
    i_vec = rd.ints(6)
    atomnum = i_vec[0]
    spin = i_vec[1] % 4
    version = i_vec[1] // 4
    if version != SCFOUT_VERSION:
        raise ValueError(f'{fname}: .scfout format version {version}; only version {SCFOUT_VERSION} '
                         '(OpenMX 3.9 / 4.0) is supported')
    if spin not in (0, 1, 3):
        raise ValueError(f'{fname}: SpinP_switch = {spin} is not supported')
    tcpycell = i_vec[5]
    order_max = rd.ints(1)[0]
    atv = rd.doubles(4 * (tcpycell + 1)).reshape(tcpycell + 1, 4)[:, 1:]
    atv_ijk = rd.ints(4 * (tcpycell + 1)).reshape(tcpycell + 1, 4)[:, 1:]
    tno = rd.ints(atomnum)
    fnan = rd.ints(atomnum)
    natn = [rd.ints(fnan[a] + 1) - 1 for a in range(atomnum)]
    ncn = [rd.ints(fnan[a] + 1) for a in range(atomnum)]
    tv = rd.doubles(12).reshape(3, 4)[:, 1:]
    rtv = rd.doubles(12).reshape(3, 4)[:, 1:]
    gxyz = rd.doubles(4 * atomnum).reshape(atomnum, 4)[:, 1:]

    def sparse():
        out = []
        for a in range(atomnum):
            blocks = []
            for h in range(fnan[a] + 1):
                b = natn[a][h]
                blocks.append(rd.doubles(tno[a] * tno[b]).reshape(tno[a], tno[b]))
            out.append(blocks)
        return out

    hks = [sparse() for _ in range(spin + 1)]
    ihks = [sparse() for _ in range(3)] if spin == 3 else None
    olp = sparse()
    olppo = [[sparse() for _ in range(order_max)] for _ in range(3)]
    olpmo = [sparse() for _ in range(3)]
    dm = [sparse() for _ in range(spin + 1)]
    idm = [sparse() for _ in range(2)]
    solver = rd.ints(1)[0]
    d_vec = rd.doubles(10)
    lines = []
    if rd.off < len(data):
        nlines = rd.ints(1)[0]
        for _ in range(nlines):
            raw = data[rd.off:rd.off + MAX_LINE_SIZE]
            rd.off += MAX_LINE_SIZE
            lines.append(raw.split(b'\0')[0].decode(errors='replace').rstrip('\n'))
    return dict(atomnum=atomnum, spin=spin, version=version, order_max=order_max,
                atv=atv, atv_ijk=atv_ijk, tno=tno, fnan=fnan, natn=natn, ncn=ncn,
                tv=tv, rtv=rtv, gxyz=gxyz, hks=hks, ihks=ihks, olp=olp, olppo=olppo,
                olpmo=olpmo, dm=dm, idm=idm, solver=solver, chemp=d_vec[0],
                e_temp=d_vec[1], n_electrons=d_vec[8], total_spin=d_vec[9],
                input_lines=lines)


# ----------------------------------------------------------------------------
# basis specification and orbital labels
# ----------------------------------------------------------------------------

def _block(lines, name):
    """Lines inside <name ... name> of an OpenMX input (case-insensitive)."""
    out, inside = [], False
    for line in lines:
        s = line.split('#')[0].strip()
        if not s:
            continue
        if s.lower().startswith('<' + name.lower()):
            inside = True
            continue
        if s.lower().startswith(name.lower() + '>'):
            break
        if inside:
            out.append(s)
    return out


def parse_basis_string(s):
    """'Pt7.0-s2p2d2f1' or 's2p2d2f1' -> [mul_s, mul_p, mul_d, ...]."""
    spec = s.split('-')[-1]
    m = re.fullmatch(r'((?:[spdfg]\d+)+)', spec)
    if not m:
        raise ValueError(f'cannot parse the basis specification "{s}"')
    muls = [0] * len(L_LETTERS)
    for letter, num in re.findall(r'([spdfg])(\d+)', spec):
        muls[L_LETTERS.index(letter)] = int(num)
    while muls and muls[-1] == 0:
        muls.pop()
    return muls


def species_basis(input_lines, basis_opts=()):
    """Species of every atom and the basis (multiplicities per l) of every species.

    From the <Definition.of.Atomic.Species and <Atoms.SpeciesAndCoordinates
    blocks of the OpenMX input; --basis options (SPECIES:s2p2d1) override.
    """
    basis, species = {}, []
    for s in _block(input_lines, 'Definition.of.Atomic.Species'):
        parts = s.split()
        basis[parts[0]] = parse_basis_string(parts[1])
    for s in _block(input_lines, 'Atoms.SpeciesAndCoordinates'):
        species.append(s.split()[1])
    for opt in basis_opts:
        name, spec = opt.split(':')
        basis[name] = parse_basis_string(spec)
    return species, basis


def orbital_labels(species, basis, tno):
    """orb_atom (1-based), orb_l, orb_mul, orb_m (0-based OpenMX m index) per orbital.

    Returns arrays of -1 for l, mul, m if the basis is not known for all atoms.
    """
    atom, ll, mul, mm = [], [], [], []
    known = len(species) == len(tno) and all(sp in basis for sp in species)
    for a, n in enumerate(tno):
        atom += [a + 1] * n
        if known:
            lab = [(l, u, m) for l, nm in enumerate(basis[species[a]])
                   for u in range(nm) for m in range(2 * l + 1)]
            if len(lab) != n:
                raise ValueError(f'atom {a + 1} ({species[a]}): the basis {basis[species[a]]} '
                                 f'gives {len(lab)} orbitals, the .scfout file has {n}')
            ll += [x[0] for x in lab]
            mul += [x[1] for x in lab]
            mm += [x[2] for x in lab]
    if not known:
        ll = mul = mm = [-1] * sum(tno)
    return (np.array(atom), np.array(ll), np.array(mul), np.array(mm))


# ----------------------------------------------------------------------------
# assembly into dense per-R matrices
# ----------------------------------------------------------------------------

def assemble(scf, origin='bra'):
    """Dense H(R) (spinor, eV), S(R), Y(R) (Ang) for all R present in the file.

    origin: how OLPpo is measured. 'bra' (OpenMX: r measured from the bra atom,
    Calc_OLPpo in SCF2File.c), 'absolute' or 'ket' (from the ket atom at its
    position in cell R); the last two only for the origin check.
    """
    na, tno = scf['atomnum'], scf['tno']
    mp = np.concatenate([[0], np.cumsum(tno)])
    n = mp[-1]
    tv = scf['tv']
    rset = {}
    for a in range(na):
        for h in range(scf['fnan'][a] + 1):
            rset.setdefault(tuple(scf['atv_ijk'][scf['ncn'][a][h]]), None)
    rlist = sorted(rset)
    ridx = {r: i for i, r in enumerate(rlist)}
    nr = len(rlist)
    huu = np.zeros((nr, n, n), complex)
    hdd = np.zeros((nr, n, n), complex)
    hud = np.zeros((nr, n, n), complex)
    S = np.zeros((nr, n, n))
    X = np.zeros((nr, 3, n, n))
    sp = scf['spin']
    for a in range(na):
        for h in range(scf['fnan'][a] + 1):
            b = scf['natn'][a][h]
            R = tuple(scf['atv_ijk'][scf['ncn'][a][h]])
            ir = ridx[R]
            sa, sb = slice(mp[a], mp[a + 1]), slice(mp[b], mp[b + 1])
            if sp == 0:
                huu[ir, sa, sb] += scf['hks'][0][a][h]
                hdd[ir, sa, sb] += scf['hks'][0][a][h]
            elif sp == 1:
                huu[ir, sa, sb] += scf['hks'][0][a][h]
                hdd[ir, sa, sb] += scf['hks'][1][a][h]
            else:
                # Band_DFT_NonCol_Optical.c: H_uu = Hks0 + i iHks0, H_dd = Hks1 + i iHks1,
                # H_ud = Hks2 + i (Hks3 + iHks2)
                huu[ir, sa, sb] += scf['hks'][0][a][h] + 1j * scf['ihks'][0][a][h]
                hdd[ir, sa, sb] += scf['hks'][1][a][h] + 1j * scf['ihks'][1][a][h]
                hud[ir, sa, sb] += scf['hks'][2][a][h] + 1j * (scf['hks'][3][a][h] + scf['ihks'][2][a][h])
            S[ir, sa, sb] += scf['olp'][a][h]
            Rc = np.array(R) @ tv
            for d in range(3):
                po = scf['olppo'][d][0][a][h]
                if origin == 'bra':
                    X[ir, d, sa, sb] += po + scf['gxyz'][a, d] * scf['olp'][a][h]
                elif origin == 'ket':
                    X[ir, d, sa, sb] += po + (scf['gxyz'][b, d] + Rc[d]) * scf['olp'][a][h]
                elif origin == 'absolute':
                    X[ir, d, sa, sb] += po
                else:
                    raise ValueError(origin)
    R = np.array(rlist, dtype=int)
    Rc = R @ tv  # Bohr
    Y = X - 0.5 * Rc[:, :, None, None] * S[:, None, :, :]
    H = np.zeros((nr, 2 * n, 2 * n), complex)
    H[:, :n, :n] = huu
    H[:, n:, n:] = hdd
    H[:, :n, n:] = hud
    if sp == 3:
        # H_du(R)_ij = conj(H_ud(-R)_ji): Hermiticity in real space
        for ir, r in enumerate(rlist):
            jr = ridx.get(tuple(-np.array(r)))
            if jr is None:
                raise ValueError(f'R = {r} present but -R missing in the neighbour list')
            H[ir, n:, :n] = hud[jr].conj().T
    return dict(R=R, H=H * HARTREE, S=S, Y=Y * BOHR, n_orb=n)


# ----------------------------------------------------------------------------
# the model (dict) used by all commands; reading/writing .pao.bin
# ----------------------------------------------------------------------------

def model_from_scfout(fname, input_file=None, basis_opts=(), check=True, symmetrize=True):
    scf = read_scfout(fname)
    lines = scf['input_lines']
    if input_file:
        lines = open(input_file, errors='replace').read().splitlines()
    species, basis = species_basis(lines, basis_opts)
    orb_atom, orb_l, orb_mul, orb_m = orbital_labels(species, basis, scf['tno'])
    asm = assemble(scf)
    model = dict(n_atoms=scf['atomnum'], n_orb=asm['n_orb'], spin_mode=scf['spin'],
                 latt=scf['tv'] * BOHR, pos=scf['gxyz'] * BOHR,
                 fermi=scf['chemp'] * HARTREE, s_cut=S_CUT_OPENMX,
                 orb_atom=orb_atom, orb_l=orb_l, orb_mul=orb_mul, orb_m=orb_m,
                 R=asm['R'], H=asm['H'], S=asm['S'], Y=asm['Y'],
                 species=species, basis=basis)
    if check:
        ok = check_model(model, scf=scf)
        if not ok:
            raise SystemExit('checks failed, see above')
    if symmetrize:
        symmetrize_y(model)
    return model


def write_pao(model, fname):
    n, nr = model['n_orb'], len(model['R'])
    with open(fname, 'wb') as f:
        f.write(MAGIC)
        np.array([model['n_atoms'], n, model['spin_mode'], nr], dtype='<i4').tofile(f)
        np.asarray(model['latt'], dtype='<f8').reshape(9).tofile(f)  # a1x a1y a1z a2x ...
        np.asarray(model['pos'], dtype='<f8').reshape(-1).tofile(f)  # atom-major
        np.array([model['fermi'], model['s_cut']], dtype='<f8').tofile(f)
        for key in ('orb_atom', 'orb_l', 'orb_mul', 'orb_m'):
            np.asarray(model[key], dtype='<i4').tofile(f)
        np.asarray(model['R'], dtype='<i4').reshape(-1).tofile(f)  # R-major
        for ir in range(nr):
            # column-major (Fortran order)
            np.asarray(model['H'][ir].T, dtype='<c16').tofile(f)
            np.asarray(model['S'][ir].T, dtype='<f8').tofile(f)
            np.asarray(model['Y'][ir].transpose(0, 2, 1), dtype='<f8').tofile(f)  # Y(n,n,3) Fortran


def read_pao(fname):
    with open(fname, 'rb') as f:
        data = f.read()
    if data[:16] != MAGIC:
        raise ValueError(f'{fname}: not a LINRES_PAO_V1 file')
    off = 16

    def take(dtype, count):
        nonlocal off
        v = np.frombuffer(data, dtype=dtype, count=count, offset=off)
        off += v.itemsize * count
        return v

    n_atoms, n, spin_mode, nr = (int(x) for x in take('<i4', 4))
    latt = take('<f8', 9).reshape(3, 3).copy()
    pos = take('<f8', 3 * n_atoms).reshape(n_atoms, 3).copy()
    fermi, s_cut = take('<f8', 2)
    orb = [take('<i4', n).astype(int) for _ in range(4)]
    R = take('<i4', 3 * nr).reshape(nr, 3).astype(int)
    H = np.zeros((nr, 2 * n, 2 * n), complex)
    S = np.zeros((nr, n, n))
    Y = np.zeros((nr, 3, n, n))
    for ir in range(nr):
        H[ir] = take('<c16', 4 * n * n).reshape(2 * n, 2 * n).T
        S[ir] = take('<f8', n * n).reshape(n, n).T
        Y[ir] = take('<f8', 3 * n * n).reshape(3, n, n).transpose(0, 2, 1)
    if off != len(data):
        raise ValueError(f'{fname}: {len(data) - off} trailing bytes')
    return dict(n_atoms=n_atoms, n_orb=n, spin_mode=spin_mode, latt=latt, pos=pos,
                fermi=float(fermi), s_cut=float(s_cut), orb_atom=orb[0], orb_l=orb[1],
                orb_mul=orb[2], orb_m=orb[3], R=R, H=H, S=S, Y=Y)


def load(fname, **kw):
    """A model from a .scfout or a .pao.bin file."""
    with open(fname, 'rb') as f:
        head = f.read(16)
    if head == MAGIC:
        return read_pao(fname)
    return model_from_scfout(fname, **kw)


# ----------------------------------------------------------------------------
# k-space and the generalized eigenproblem
# ----------------------------------------------------------------------------

def fourier(model, kfrac, key):
    ph = np.exp(2j * np.pi * (model['R'] @ np.asarray(kfrac, float)))
    return np.tensordot(ph, model[key], axes=(0, 0))


def geneig(Hk, Sorb, s_cut):
    """Canonical orthogonalization with the OpenMX penalty (Band_DFT_NonCol_Optical.c).

    Returns eigenvalues (eV, penalized/decoupled states included) and the
    number of penalized and decoupled overlap directions.
    """
    n = Sorb.shape[0]
    s, U = np.linalg.eigh(Sorb)
    T1 = U / np.sqrt(np.abs(s))
    T = np.zeros((2 * n, 2 * n), complex)
    T[:n, :n] = T1
    T[n:, n:] = T1
    Hp = T.conj().T @ Hk @ T
    npen = ndec = 0
    for i in range(n):
        if s[i] < s_cut:
            npen += 1
            pen = ((s[i] / s_cut) ** -2.0 - 1.0) * HARTREE
            Hp[i, i] += pen
            Hp[i + n, i + n] += pen
        if Hp[i, i].real > 1.0e3 * HARTREE:
            ndec += 1
            for j in (i, i + n):
                Hp[j, :] = 0
                Hp[:, j] = 0
                Hp[j, j] = 1.0e4 * HARTREE
    return np.linalg.eigvalsh(Hp), npen, ndec, s.min()


# ----------------------------------------------------------------------------
# checks
# ----------------------------------------------------------------------------

def _minus_index(R):
    idx = {tuple(r): i for i, r in enumerate(R)}
    return [idx.get(tuple(-r)) for r in R]


def herm_errors(model):
    """Max relative errors of H(-R) = H(R)^+, S(-R) = S(R)^T, Y(-R) = Y(R)^+."""
    R = model['R']
    mi = _minus_index(R)
    if any(m is None for m in mi):
        raise ValueError('the set of R vectors is not closed under R -> -R')
    eh = es = ey = 0.0
    for i, j in enumerate(mi):
        eh = max(eh, np.abs(model['H'][j] - model['H'][i].conj().T).max())
        es = max(es, np.abs(model['S'][j] - model['S'][i].T).max())
        ey = max(ey, np.abs(model['Y'][j] - model['Y'][i].transpose(0, 2, 1).conj()).max())
    return (eh / np.abs(model['H']).max(), es / np.abs(model['S']).max(),
            ey / np.abs(model['Y']).max())


def min_eig_s(model, nk=4):
    smin = np.inf
    for k in np.ndindex(nk, nk, nk):
        Sk = fourier(model, np.array(k) / nk, 'S')
        smin = min(smin, np.linalg.eigvalsh(Sk).min())
    return smin


def symmetrize_y(model):
    """Y(R) <- 1/2 (Y(R) + Y(-R)^+), so that the position matrix X(k) is exactly Hermitian.

    OpenMX computes OLPpo by integration on the real-space grid (Calc_OLPpo in
    SCF2File.c) but OLP in Fourier space, so Y(-R) = Y(R)^+ holds only to the
    grid accuracy (typically 1e-6..1e-4 relative).
    """
    mi = _minus_index(model['R'])
    Y = model['Y']
    model['Y'] = 0.5 * (Y + Y[mi].transpose(0, 1, 3, 2).conj())


def check_model(model, scf=None, tol=1e-8, tol_y=1e-3):
    """Symmetry checks. tol for H and S, tol_y for Y (grid-integrated in OpenMX)."""
    ok = True
    eh, es, ey = herm_errors(model)
    print(f'H(-R) = H(R)^+  max rel. error {eh:.2e}  {"OK" if eh < tol else "FAILED"}')
    print(f'S(-R) = S(R)^T  max rel. error {es:.2e}  {"OK" if es < tol else "FAILED"}')
    print(f'Y(-R) = Y(R)^+  max rel. error {ey:.2e}  {"OK" if ey < tol_y else "FAILED"} '
          f'(grid integration error of OLPpo; tolerance {tol_y:.0e}; Y is symmetrized on output)')
    ok = eh < tol and es < tol
    if ey >= tol_y:
        ok = False
        if scf is not None:
            print('Y check failed with OLPpo measured from the bra atom; trying other origins:')
            for origin in ('absolute', 'ket'):
                asm = assemble(scf, origin=origin)
                _, _, e = herm_errors(dict(model, Y=asm['Y']))
                print(f'  origin {origin:8s}: max rel. error {e:.2e}  {"passes" if e < tol_y else "fails"}')
            print('The origin convention of OLPpo differs from the one assumed; stopping.')
    if scf is not None:
        # atv = atv_ijk . tv (consistency of the lattice translations)
        e = np.abs(scf['atv_ijk'] @ scf['tv'] - scf['atv']).max()
        print(f'atv = atv_ijk.tv  max error {e:.2e} Bohr  {"OK" if e < 1e-6 else "FAILED"}')
        ok = ok and e < 1e-6
    if model['orb_l'][0] >= 0:
        print('orbital count per atom matches the basis specification: OK')
    else:
        print('WARNING: basis specification unknown, orbital labels set to -1 '
              '(OHE/OREE need them; pass --input or --basis)')
    smin = min_eig_s(model)
    print(f'smallest eigenvalue of S(k) on a 4x4x4 grid: {smin:.3e}  (s_cut = {model["s_cut"]:.1e})')
    return ok


# ----------------------------------------------------------------------------
# commands
# ----------------------------------------------------------------------------

def def_projections(model):
    """Per atom: 1-based spinor indices of all its orbitals (up and down)."""
    n = model['n_orb']
    out = []
    for a in range(model['n_atoms']):
        idx = [int(i) + 1 for i in np.nonzero(model['orb_atom'] == a + 1)[0]]
        out.append(idx + [i + n for i in idx])
    return out


def cmd_convert(a):
    model = model_from_scfout(a.scfout, a.input, a.basis or ())
    out = a.output or re.sub(r'\.scfout$', '', a.scfout) + '.pao.bin'
    write_pao(model, out)
    print(f'wrote {out}: {model["n_atoms"]} atoms, n_orb = {model["n_orb"]}, '
          f'{len(model["R"])} R vectors, spin mode {model["spin_mode"]}')


def cmd_check(a):
    model = model_from_scfout(a.scfout, a.input, a.basis or (), check=False, symmetrize=False)
    ok = check_model(model, scf=read_scfout(a.scfout))
    sys.exit(0 if ok else 1)


def cmd_info(a):
    m = load(a.file, check=False)
    print('atoms        ', m['n_atoms'])
    if 'species' in m:
        print('species      ', m['species'])
        print('basis        ', {k: ''.join(f'{L_LETTERS[l]}{n}' for l, n in enumerate(v) if n)
                                for k, v in m['basis'].items()})
    print('n_orb        ', m['n_orb'], '(spinor size', 2 * m['n_orb'], ')')
    print('spin mode    ', m['spin_mode'])
    print('n_R          ', len(m['R']))
    print('Fermi level  ', f'{m["fermi"]:.6f} eV')
    print('s_cut        ', m['s_cut'])
    print('lattice (Ang, rows a1..a3)')
    print(m['latt'])
    print('positions (Ang)')
    print(m['pos'])
    print(f'min eig S(k) (4x4x4 grid): {min_eig_s(m):.3e}')


def cmd_eig(a):
    m = load(a.file, check=False)
    k = [a.k1, a.k2, a.k3]
    Hk = fourier(m, k, 'H')
    Sk = fourier(m, k, 'S')
    w, npen, ndec, smin = geneig(Hk, Sk, m['s_cut'])
    print(f'# k (fractional) = {k}; min eig S = {smin:.3e}; penalized {npen}, decoupled {ndec}')
    print(f'# Fermi level {m["fermi"]:.6f} eV = {m["fermi"] / HARTREE:.8f} Hartree')
    print('#   n        E (eV)       E-EF (eV)     E (Hartree)')
    for i, e in enumerate(w):
        print(f'{i + 1:5d} {e:14.8f} {e - m["fermi"]:14.8f} {e / HARTREE:14.10f}')


def read_band(path):
    """OpenMX .Band file (Band_DFT_kpath.c): energies in Hartree, k in units of the
    reciprocal lattice vectors. Returns (ChemP, spin switch, [(k, [E_spin0, E_spin1...])])."""
    with open(path) as f:
        tok = f.read().split('\n')
    n, spin, chemp = tok[0].split()
    spin = int(spin)
    nkpath = int(tok[2].split()[0])
    words = ' '.join(tok[3 + nkpath:]).split()
    pts, i = [], 0
    while i < len(words):
        es = []
        for _ in range(spin + 1):
            nb = int(words[i])
            k = [float(x) for x in words[i + 1:i + 4]]
            es.append(np.array([float(x) for x in words[i + 4:i + 4 + nb]]))
            i += 4 + nb
        pts.append((k, es))
    return float(chemp), spin, pts


def cmd_band(a):
    m = load(a.file, check=False)
    chemp, spin, pts = read_band(a.band)
    n = m['n_orb']
    print(f'# {len(pts)} k-points; ChemP .Band {chemp:.10f} Ha, file {m["fermi"] / HARTREE:.10f} Ha')
    worst, worst_k = 0.0, None
    for k, es in pts:
        w, _, ndec, _ = geneig(fourier(m, k, 'H'), fourier(m, k, 'S'), m['s_cut'])
        w = w / HARTREE
        if spin == 0 and m['spin_mode'] != 3:
            ref = np.sort(np.concatenate([es[0], es[0]]))
        else:
            ref = np.sort(np.concatenate(es))
        nb = min(len(ref), len(w) - 2 * ndec)
        if a.emax is not None:
            nb = min(nb, int(np.sum(ref < chemp + a.emax / HARTREE)))
        d = np.max(np.abs(w[:nb] - ref[:nb])) if nb else 0.0
        if d > worst:
            worst, worst_k = d, k
    print(f'# max |E_pao - E_Band| = {worst:.3e} Ha = {worst * HARTREE:.3e} eV at k = {worst_k}')
    sys.exit(0 if worst * HARTREE < a.tol else 1)


def cmd_moments(a):
    """Mulliken charges and spin moments per atom from a k-grid sum (canonical
    eigenproblem without penalty), to compare with the Mulliken populations in the
    OpenMX .out file. Use the scf.Kgrid and scf.ElectronicTemperature of the run."""
    m = load(a.file, check=False)
    n, nat = m['n_orb'], m['n_atoms']
    kT = a.temperature * 8.617333262e-5
    pauli = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1.0, -1.0])]
    nk = a.nk
    q = np.zeros(nat)
    mag = np.zeros((nat, 3))
    for k in np.ndindex(*nk):
        kf = (np.array(k) + 0.5 * (1 - np.array(nk) % 2)) / np.array(nk)   # OpenMX grid
        Hk, Sk = fourier(m, kf, 'H'), fourier(m, kf, 'S')
        s, U = np.linalg.eigh(Sk)
        T = np.kron(np.eye(2), U / np.sqrt(s))
        w, Z = np.linalg.eigh(T.conj().T @ Hk @ T)
        C = T @ Z
        f = 0.5 * (1 - np.tanh((w - m['fermi']) / (2 * kT)))
        for op, out in [(np.eye(2), None)] + [(p_, al) for al, p_ in enumerate(pauli)]:
            SC = np.kron(op, Sk) @ C
            contrib = np.real(np.einsum('in,in,n->i', C.conj(), SC, f))
            per_atom = np.bincount(np.tile(m['orb_atom'], 2) - 1, contrib, nat)
            if out is None:
                q += per_atom
            else:
                mag[:, out] += per_atom
    q /= np.prod(nk)
    mag /= np.prod(nk)
    print(f'# k-grid {nk}, T = {a.temperature} K; spin moments in muB (no factor 1/2)')
    print('# atom   N_electrons        m_x        m_y        m_z')
    for i in range(nat):
        print(f'{i + 1:6d} {q[i]:13.6f} {mag[i, 0]:10.5f} {mag[i, 1]:10.5f} {mag[i, 2]:10.5f}')
    print(f'{"total":>6s} {q.sum():13.6f} {mag[:, 0].sum():10.5f} {mag[:, 1].sum():10.5f} '
          f'{mag[:, 2].sum():10.5f}')


def cmd_json(a):
    m = load(a.file, check=False)
    model = {'model_type': 'openmx_pao',
             'openmx_pao': {'pao_file': a.file, 'v_type': 'full', 'projection': 'mulliken',
                            'eig_method': 'canonical', 'fermi': m['fermi']},
             'def_projections': def_projections(m)}
    print(json.dumps({'model': model}, indent=2))


def cmd_hr(a):
    """Wannier90 _hr.dat of H(R) (meaningful only for S = 1, e.g. synthetic models)."""
    m = load(a.file, check=False)
    nw, nr = 2 * m['n_orb'], len(m['R'])
    with open(a.out, 'w') as f:
        f.write(f'written by openmx_scfout.py hr from {a.file}\n{nw}\n{nr}\n')
        for i in range(0, nr, 15):
            f.write(' '.join(['1'] * min(15, nr - i)) + '\n')
        for ir in range(nr):
            r = m['R'][ir]
            for j in range(nw):
                for i in range(nw):
                    h = m['H'][ir, i, j]
                    f.write(f'{r[0]:5d}{r[1]:5d}{r[2]:5d}{i + 1:5d}{j + 1:5d}'
                            f' {h.real:22.15e} {h.imag:22.15e}\n')
    print(f'wrote {a.out}')


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = p.add_subparsers(dest='cmd', required=True)
    for name in ('convert', 'check'):
        s = sp.add_parser(name)
        s.add_argument('scfout')
        if name == 'convert':
            s.add_argument('-o', '--output')
        s.add_argument('--input', help='OpenMX input file (default: the copy stored in the .scfout)')
        s.add_argument('--basis', action='append', help='SPECIES:s2p2d1, overrides the input file')
    s = sp.add_parser('info')
    s.add_argument('file')
    s = sp.add_parser('eig')
    s.add_argument('file')
    for c in ('k1', 'k2', 'k3'):
        s.add_argument(c, type=float)
    s = sp.add_parser('band', help='compare eigenvalues with an OpenMX .Band file')
    s.add_argument('file')
    s.add_argument('band')
    s.add_argument('--emax', type=float, help='only bands below E_F + emax (eV)')
    s.add_argument('--tol', type=float, default=1e-6, help='pass tolerance in eV (default 1e-6)')
    s = sp.add_parser('moments', help='Mulliken charges and spin moments per atom')
    s.add_argument('file')
    s.add_argument('--nk', type=int, nargs=3, required=True, help='k-grid (scf.Kgrid)')
    s.add_argument('--temperature', type=float, default=300.0,
                   help='scf.ElectronicTemperature in K (default 300)')
    s = sp.add_parser('json')
    s.add_argument('file')
    s = sp.add_parser('hr')
    s.add_argument('file')
    s.add_argument('out')
    s = sp.add_parser('synthetic')
    s.add_argument('--out-dir', default='.')
    s.add_argument('--seed', type=int, default=1)
    a = p.parse_args()
    if a.cmd == 'synthetic':
        from openmx_pao_synthetic import cmd_synthetic
        cmd_synthetic(a)
        return
    dict(convert=cmd_convert, check=cmd_check, info=cmd_info, eig=cmd_eig, band=cmd_band, moments=cmd_moments,
         json=cmd_json, hr=cmd_hr)[a.cmd](a)


if __name__ == '__main__':
    main()

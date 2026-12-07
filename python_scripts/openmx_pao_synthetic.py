#!/usr/bin/env python3
"""Synthetic .pao.bin models for the tests of the openmx_pao model.

Used by `openmx_scfout.py synthetic --out-dir DIR [--seed N]`, which writes

  unit.pao.bin        small random non-orthogonal model for the unit tests:
                      2 atoms with s and p orbitals (n_orb = 8), non-collinear
                      (spin_mode 3) with a small up-down term, 13 R vectors,
                      min eig S(k) ~ 0.05, random bond-centred Y(R)
  base.pao.bin        an orthogonal-free random model (as unit.pao.bin, other seed)
  redundant.pao.bin   base.pao.bin with one extra orbital that is nearly linearly
                      dependent on orbital 1 (min eig S ~ 1e-12 < s_cut/30): the
                      eigenvalues of the other states agree with base.pao.bin to
                      ~1e-6, the redundant direction is decoupled
  ref.pao.bin         orthogonal reference: random short-range spinor H(R),
                      S(R) = delta_R0, point orbitals Y_ij(R) = tau_i delta_ij delta_R0
  trans.pao.bin       ref.pao.bin in a transformed, non-orthogonal basis
                      T(R) = t(R) (x) 1_spin (R = 0 and nearest neighbours):
                        H' = T^+ H T, S' = T^+ S T,
                        X'^a = T^+ X^a T + i/2 (T^+ S d_aT - d_aT^+ S T)
                      obtained on a k-mesh and Fourier transformed back.
  ref_hr.dat          ref.pao.bin as a Wannier90 _hr.dat (wann_model f_type 0)

All observables that do not depend on the basis (cond, she, total cisp, band
curvature) must agree between ref.pao.bin and trans.pao.bin.
"""
import os

import numpy as np

import openmx_scfout as om

LATT = np.array([[3.0, 0.0, 0.0], [0.3, 3.2, 0.0], [0.2, 0.1, 3.4]])  # rows a1, a2, a3 (Ang)
POS = np.array([[0.0, 0.0, 0.0], [1.4, 1.5, 1.6]])
# R = 0, +-a_i, +-(a_i - a_j): 13 vectors
R_SET = [(0, 0, 0)]
for r in [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, -1, 0), (0, 1, -1), (1, 0, -1)]:
    R_SET += [r, tuple(-x for x in r)]
R_SET = np.array(R_SET)


def sp_labels(n_atoms=2):
    """s, px, py, pz per atom (OpenMX order)."""
    atom, ll, mul, mm = [], [], [], []
    for a in range(n_atoms):
        for l, m in [(0, 0), (1, 0), (1, 1), (1, 2)]:
            atom.append(a + 1)
            ll.append(l)
            mul.append(0)
            mm.append(m)
    return [np.array(x) for x in (atom, ll, mul, mm)]


def _minus(R):
    idx = {tuple(r): i for i, r in enumerate(R)}
    return [idx[tuple(-r)] for r in R]


def random_model(rng, s_target=0.05, spin_mode=3, orthogonal=False):
    """Random short-range spinor H(R), overlap S(R) and bond-centred Y(R)."""
    nf = 8
    n2 = 2 * nf
    R = R_SET
    nr = len(R)
    mi = _minus(R)
    orb_atom, orb_l, orb_mul, orb_m = sp_labels()
    tau = POS[orb_atom - 1]
    H = np.zeros((nr, n2, n2), complex)
    S = np.zeros((nr, nf, nf))
    Y = np.zeros((nr, 3, nf, nf))
    eps = rng.uniform(-4, 4, nf)
    for ir in range(nr):
        j = mi[ir]
        if j < ir:
            continue
        if ir == j:  # R = 0
            A = rng.normal(size=(nf, nf)) * 0.8
            h0 = np.diag(eps) + 0.5 * (A + A.T)
            H[ir, :nf, :nf] = h0
            H[ir, nf:, nf:] = h0 + (0.3 * np.diag(rng.normal(size=nf)) if spin_mode != 0 else 0)
            if spin_mode == 3:
                B = (rng.normal(size=(nf, nf)) + 1j * rng.normal(size=(nf, nf))) * 0.08
                H[ir, :nf, nf:] = B
                H[ir, nf:, :nf] = B.conj().T
                C = 1j * rng.normal(size=(nf, nf)) * 0.05
                C = C - C.conj().T
                H[ir, :nf, :nf] += C
                H[ir, nf:, nf:] -= C
            H[ir] = 0.5 * (H[ir] + H[ir].conj().T)
            A = rng.normal(size=(nf, nf))
            S[ir] = 0.5 * (A + A.T)
            np.fill_diagonal(S[ir], 0)
            for a in range(3):
                A = rng.normal(size=(nf, nf)) * 0.2
                Y[ir, a] = np.diag(tau[:, a]) + 0.5 * (A + A.T)
        else:
            h = rng.normal(size=(nf, nf)) * 0.7
            M = np.zeros((n2, n2), complex)
            M[:nf, :nf] = h
            M[nf:, nf:] = h + (0.2 * rng.normal(size=(nf, nf)) if spin_mode != 0 else 0)
            if spin_mode == 3:
                M[:nf, nf:] = (rng.normal(size=(nf, nf)) + 1j * rng.normal(size=(nf, nf))) * 0.05
                M[nf:, :nf] = (rng.normal(size=(nf, nf)) + 1j * rng.normal(size=(nf, nf))) * 0.05
            H[ir] = M
            H[j] = M.conj().T
            S[ir] = rng.normal(size=(nf, nf))
            S[j] = S[ir].T
            for a in range(3):
                Y[ir, a] = rng.normal(size=(nf, nf)) * 0.3
                Y[j, a] = Y[ir, a].T
    S0 = S.copy()
    if orthogonal:
        S = np.zeros_like(S)
        S[0] = np.eye(nf)
        Y = np.zeros_like(Y)
        for a in range(3):
            Y[0, a] = np.diag(tau[:, a])
    else:
        # scale the off-diagonal overlap so that min eig S(k) ~ s_target
        def build(c):
            Sc = c * S0
            Sc[0] += np.eye(nf)
            return Sc

        lo, hi = 0.0, 1.0
        while min_eig(R, build(hi)) > s_target:
            hi *= 2
        for _ in range(60):
            c = 0.5 * (lo + hi)
            if min_eig(R, build(c)) > s_target:
                lo = c
            else:
                hi = c
        S = build(lo)
        # keep Y consistent in scale with S (only Hermiticity matters for the tests)
    return dict(n_atoms=2, n_orb=nf, spin_mode=spin_mode, latt=LATT, pos=POS, fermi=0.0,
                s_cut=om.S_CUT_OPENMX, orb_atom=orb_atom, orb_l=orb_l, orb_mul=orb_mul,
                orb_m=orb_m, R=R.copy(), H=H, S=S, Y=Y)


def min_eig(R, S, nk=6):
    smin = np.inf
    for k in np.ndindex(nk, nk, nk):
        ph = np.exp(2j * np.pi * (R @ (np.array(k) / nk)))
        smin = min(smin, np.linalg.eigvalsh(np.tensordot(ph, S, axes=(0, 0))).min())
    return smin


def redundant(model, delta=1e-6):
    """Add an orbital phi' = phi_1 + delta * phi_2 (same atom); k-independent T."""
    nf = model['n_orb']
    T = np.zeros((nf, nf + 1))
    T[:, :nf] = np.eye(nf)
    T[0, nf] = 1.0
    T[1, nf] = delta
    T2 = np.zeros((2 * nf, 2 * (nf + 1)))
    T2[:nf, :nf + 1] = T
    T2[nf:, nf + 1:] = T
    m = dict(model)
    m['n_orb'] = nf + 1
    m['H'] = np.einsum('ji,rjk,kl->ril', T2, model['H'], T2)
    m['S'] = np.einsum('ji,rjk,kl->ril', T, model['S'], T)
    m['Y'] = np.einsum('ji,rajk,kl->rail', T, model['Y'], T)
    m['orb_atom'] = np.append(model['orb_atom'], model['orb_atom'][0])
    for key in ('orb_l', 'orb_mul', 'orb_m'):
        m[key] = -np.ones(nf + 1, int)  # labels unknown (no L for this file)
    return m


def transformed(ref, rng, nmesh=7, tscale=0.05):
    """ref (orthogonal) in the basis chi'_j(k) = sum_i chi_i(k) T_ij(k)."""
    nf = ref['n_orb']
    latt = ref['latt']
    Rt = np.array([(0, 0, 0), (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)])
    t = [np.eye(nf) + 0.1 * rng.normal(size=(nf, nf))] + \
        [tscale * rng.normal(size=(nf, nf)) for _ in range(len(Rt) - 1)]
    t = np.array(t)
    Rc_t = Rt @ latt
    Rc_ref = ref['R'] @ latt
    half = nmesh // 2
    box = np.array([(i, j, k) for i in range(-half, half + 1) for j in range(-half, half + 1)
                    for k in range(-half, half + 1)])
    Hn = np.zeros((len(box), 2 * nf, 2 * nf), complex)
    Sn = np.zeros((len(box), nf, nf), complex)
    Yn = np.zeros((len(box), 3, nf, nf), complex)
    for kk in np.ndindex(nmesh, nmesh, nmesh):
        kf = np.array(kk) / nmesh
        ph_r = np.exp(2j * np.pi * (ref['R'] @ kf))
        ph_t = np.exp(2j * np.pi * (Rt @ kf))
        Hk = np.tensordot(ph_r, ref['H'], axes=(0, 0))
        Sk = np.tensordot(ph_r, ref['S'], axes=(0, 0))
        Xk = np.tensordot(ph_r, ref['Y'], axes=(0, 0))  # (3, nf, nf)
        Tk = np.tensordot(ph_t, t, axes=(0, 0))
        dT = np.array([np.tensordot(1j * Rc_t[:, a] * ph_t, t, axes=(0, 0)) for a in range(3)])
        T2 = np.zeros((2 * nf, 2 * nf), complex)
        T2[:nf, :nf] = Tk
        T2[nf:, nf:] = Tk
        Hp = T2.conj().T @ Hk @ T2
        Sp = Tk.conj().T @ Sk @ Tk
        Xp = np.array([Tk.conj().T @ Xk[a] @ Tk
                       + 0.5j * (Tk.conj().T @ Sk @ dT[a] - dT[a].conj().T @ Sk @ Tk) for a in range(3)])
        phb = np.exp(-2j * np.pi * (box @ kf)) / nmesh ** 3
        Hn += phb[:, None, None] * Hp
        Sn += phb[:, None, None] * Sp
        Yn += phb[:, None, None, None] * Xp
    imag_s = np.abs(Sn.imag).max()
    imag_y = np.abs(Yn.imag).max()
    keep = [i for i in range(len(box))
            if max(np.abs(Hn[i]).max(), np.abs(Sn[i]).max(), np.abs(Yn[i]).max()) > 1e-13]
    m = dict(ref)
    m['R'] = box[keep]
    m['H'] = Hn[keep]
    m['S'] = Sn[keep].real
    m['Y'] = Yn[keep].real
    eh, es, ey = om.herm_errors(m)
    return m, dict(imag_s=imag_s, imag_y=imag_y, herm=(eh, es, ey), nr=len(keep))


def cmd_synthetic(a):
    os.makedirs(a.out_dir, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    unit = random_model(rng)
    p = os.path.join(a.out_dir, 'unit.pao.bin')
    om.write_pao(unit, p)
    print(f'wrote {p}: n_R = {len(unit["R"])}, min eig S = {min_eig(unit["R"], unit["S"]):.4f}')

    base = random_model(rng, s_target=0.2)
    om.write_pao(base, os.path.join(a.out_dir, 'base.pao.bin'))
    red = redundant(base)
    om.write_pao(red, os.path.join(a.out_dir, 'redundant.pao.bin'))
    print(f'wrote base.pao.bin and redundant.pao.bin: min eig S = '
          f'{min_eig(red["R"], red["S"], 3):.3e}')

    ref = random_model(rng, orthogonal=True)
    om.write_pao(ref, os.path.join(a.out_dir, 'ref.pao.bin'))
    trans, info = transformed(ref, rng)
    om.write_pao(trans, os.path.join(a.out_dir, 'trans.pao.bin'))
    print(f'wrote ref.pao.bin and trans.pao.bin: trans n_R = {info["nr"]}, '
          f'max imag S {info["imag_s"]:.1e}, Y {info["imag_y"]:.1e}, '
          f'Hermiticity errors H/S/Y {info["herm"][0]:.1e} {info["herm"][1]:.1e} {info["herm"][2]:.1e}, '
          f'min eig S = {min_eig(trans["R"], trans["S"], 4):.3f}')

    class _A:
        pass
    h = _A()
    h.file = os.path.join(a.out_dir, 'ref.pao.bin')
    h.out = os.path.join(a.out_dir, 'ref_hr.dat')
    om.cmd_hr(h)

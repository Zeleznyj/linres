# Linear response in the OpenMX non-orthogonal PAO basis (`model_type: "openmx_pao"`)

`openmx_pao_model.f90` computes all linres quantities (cond, cisp, she, ohe, oree, spectrum;
formulas 1, 2, 3, 11, 12, 21, 22, 23, 101–104) directly from the OpenMX Hamiltonian H(R),
overlap S(R) and position integrals in the non-orthogonal pseudo-atomic-orbital (PAO) basis,
without Wannierization. OpenMX itself is not modified.

## Workflow

1. OpenMX (3.9 or 4.0): add `HS.fileout on` to the input. This writes `System.Name.scfout`
   (format version 3), which contains H, S, the position integrals `OLPpo` and a copy of the
   input file. Collinear (`scf.SpinPolarization off|on`) and non-collinear (`NC`, with or without
   SOC) calculations are supported.
2. Convert:
   ```
   python3 python_scripts/openmx_scfout.py convert System.scfout -o System.pao.bin
   ```
   The checks of `openmx_scfout.py check` are run first; the conversion stops if they fail.
   The basis of each species is taken from the `<Definition.of.Atomic.Species` block of the
   input stored in the `.scfout` file (override with `--input System.dat` or
   `--basis Pt:s2p2d2f1`).
3. Model part of the json input:
   ```
   python3 python_scripts/openmx_scfout.py json System.pao.bin > model.json
   ```
   and add a `calculation` section as for any other model.
4. Checks: `openmx_scfout.py info System.pao.bin`;
   `openmx_scfout.py band System.pao.bin System.Band` compares the eigenvalues with the OpenMX
   `.Band` file at all its k-points; `openmx_scfout.py eig System.pao.bin k1 k2 k3` (fractional k)
   prints the eigenvalues at one k (eV, eV relative to E_F, Hartree);
   `openmx_scfout.py moments System.pao.bin --nk 12 12 12 --temperature 300` gives Mulliken charges
   and spin moments per atom to compare with the OpenMX `.out`.

## Input keys

| key | meaning |
|---|---|
| `model.openmx_pao.pao_file` | path to `System.pao.bin` (required) |
| `model.openmx_pao.v_type` | velocity: `"full"` (default), `"centres"`, `"dHdk"` (see below) |
| `model.openmx_pao.projection` | atom projections of the spin: `"mulliken"` (default) or `"lowdin"` |
| `model.openmx_pao.eig_method` | `"canonical"` (default, OpenMX's scheme) or `"cholesky"` |
| `model.openmx_pao.s_cut` | overlap eigenvalue threshold; default from the file (1e-9, OpenMX's `Threshold_OLP_Eigen`) |
| `model.openmx_pao.fermi` | Fermi level in eV; default from the file (OpenMX `ChemP`). Energies are shifted so that E_F = 0 |
| `model.def_projections` | orbital lists (1-based spinor indices); each projection must contain both spin copies (i and i + n_orb) of its orbitals. `openmx_scfout.py json` writes one projection per atom |

The lattice vectors and atomic positions are taken from the file.

## Conventions

- Basis orbital i in cell R: φ_iR(r) = φ_i(r − τ_i − R), τ_i the position of its atom (OpenMX `Gxyz`).
- H_ij(R) = ⟨φ_i0|H|φ_jR⟩, S_ij(R) = ⟨φ_i0|φ_jR⟩, X^a_ij(R) = ⟨φ_i0|r_a|φ_jR⟩.
  Stored is the **bond-centred** position matrix Y^a(R) = X^a(R) − ½ R_a S(R), which satisfies
  Y(−R) = Y(R)†.
- Phase convention: M(k) = Σ_R e^{ik·R} M(R) (phases with R only), as `wann_model` f_type 0.
- Spinor basis: all n_orb orbitals ↑ (OpenMX order), then all n_orb orbitals ↓, along the global
  z axis of OpenMX. The overlap is S = S_orb ⊗ 1.
- Orbital order within an atom (OpenMX, `Set_Orbitals_Grid.c`): l = 0..lmax, then the
  multiplicity, then m with the real harmonics (all with positive prefactors, `AngularF.c`)
  - p: x, y, z
  - d: 3z²−r², x²−y², xy, xz, yz
  - f: z(5z²−3r²), x(5z²−r²), y(5z²−r²), z(x²−y²), xyz, x(x²−3y²), y(3x²−y²)

  The file stores (atom, l, multiplicity, m index) for every orbital.
- Units: eV, Å, k in 1/Å, velocities in Å/s. Conversions use OpenMX's constants
  (27.2113845 eV/Hartree, 0.529177249 Å/Bohr).
- Non-collinear H: H↑↑ = Hks[0] + i iHks[0], H↓↓ = Hks[1] + i iHks[1],
  H↑↓ = Hks[2] + i(Hks[3] + iHks[2]) (`Band_DFT_NonCol_Optical.c`); H↓↑ is built by Hermiticity in
  real space, H↓↑_ij(R) = conj(H↑↓_ji(−R)).
- Position integrals: OpenMX measures `OLPpo` from the bra atom (`Calc_OLPpo` in `SCF2File.c`),
  so X(R) = OLPpo + τ_bra S(R). OpenMX integrates `OLPpo` on the real-space grid (but `OLP` in
  Fourier space), so Y(−R) = Y(R)† holds only to the grid accuracy (typically 1e-6 to 1e-4
  relative). The converter checks this with a tolerance of 1e-3, which also identifies the origin
  convention (the alternatives give O(1) errors), and symmetrizes Y(R) ← ½(Y(R) + Y(−R)†).

## Methods

All operators enter through their basis matrices A_ij(k) = ⟨χ_ik|A|χ_jk⟩; eigenbasis matrix
elements are C†AC. Products of operators (e.g. the spin current ½{s, v}) are formed from
eigenbasis matrices, never from basis matrices (which would need S⁻¹). This is done in
`quantity_ops` for all models.

### Generalized eigenproblem
H C = S C E with C†SC = 1 (`geneigen` in `eval_k_helpers.f90`).

- `canonical` (default, as OpenMX): S_orb = U diag(s) U†, T = U s^{-1/2}, H′ = T†HT. For s_i < s_cut
  a penalty (s_i/s_cut)^{-2} − 1 Hartree is added to H′_ii (both spin copies); if H′_ii then exceeds
  10³ Hartree the direction is decoupled (rows/columns zeroed, H′_ii = 10⁴ Hartree). C = TZ; the
  columns of C of decoupled states are set to zero (their energies, 10⁴ Hartree, are kept, so
  they never contribute to response functions).
- `cholesky`: S = LL†, H′ = L⁻¹HL⁻†, C = L⁻†Z. No penalty; if the factorization fails at a k-point,
  the canonical method is used there.

At the end of the run, rank 0 prints the number of k-points with penalized and decoupled
directions (and Cholesky fallbacks) and the smallest overlap eigenvalue encountered.

### Velocity
ħ v^a_nm = [C†(∂_aH − ½(E_n + E_m) ∂_aS)C]_nm + i(E_n − E_m)[C†𝒳^aC]_nm

| v_type | 𝒳 | equivalent for S = 1 |
|---|---|---|
| `full` | 𝒳(k) = Σ_R e^{ik·R} Y(R) | wann f_type −1 |
| `centres` | 𝒳_ij(k) = ½(τ_i + τ_j) S_ij(k) | wann f_type 2 |
| `dHdk` | 0 | wann f_type 0 |

The diagonal equals ∂E_n/∂k_a/ħ for all v_type (generalized Hellmann–Feynman). The result does
not depend on the origin of the positions (Y → Y + dS leaves v unchanged).

### Band curvature (formulas 22, 23)
∂_a∂_bE_n = [C†(∂_a∂_bH − E_n∂_a∂_bS)C]_nn − ∂_aE_n B^b_nn − ∂_bE_n B^a_nn
+ Σ_{m≠n} 2Re[conj(Q̃^a_mn) Q̃^b_mn]/(E_n − E_m), with B^a = C†∂_aS C, Q̃^a_mn = [C†(∂_aH − E_n∂_aS)C]_mn.
Degenerate pairs are skipped as in the default implementation.

### Spin
σ^α = S_orb ⊗ σ^α_Pauli (no factor ½). Atom projections on an orbital set P:
- Mulliken: σ^(P)_ij = ½([i∈P] + [j∈P]) σ_ij,
- Löwdin: σ^(P) = (S_orb^{1/2} Π_P S_orb^{1/2}) ⊗ σ_Pauli.

Both sum exactly to σ over a partition of the orbitals. Projections are conventions: they are not
invariant under a change of basis.

### Orbital angular momentum (ohe, oree)
Atom-centred approximation: L = S^{1/2} Λ S^{1/2} ⊗ 1_spin, Λ the block-diagonal on-site L matrices
of the real harmonics (per atom, l shell and multiplicity; l ≤ 3). The Λ blocks are computed
exactly from the polynomial form of OpenMX's real harmonics and checked at start-up (Hermiticity,
[L_x, L_y] = iL_z, L² = l(l+1)). With a projection only the atoms in P contribute to Λ.

## Implementation notes

- The model overrides `diagonalize`, `velocity_ele` and `band_curvature` of `gen_model`
  (`nonorth = .true.`); `create_vk` is only available for `v_type: dHdk` (diagnostics) and
  `create_vk_dk` is not available. `create_Hk` returns H(k) in the non-orthogonal basis; its
  standard eigenvalues are not band energies.
- H, S and Y are Fourier transformed over half of the R set (H(−R) = H(R)†), with one zgemm per
  matrix type and all needed derivative columns. Second derivatives are added to this pass once
  a band curvature has been requested. H, S, their derivatives, 𝒳, the eigendecomposition of S and
  C†∂H C, C†∂S C are cached for the last k.
- `H(R) − E_F S(R)` is used internally, so the eigenvalues are relative to the Fermi level.

## File format `System.pao.bin`
Little-endian stream (read with `access='stream'`):
```
char[16]   magic "LINRES_PAO_V1"  (space-padded)
int32      n_atoms, n_orb, spin_mode (0, 1 or 3), n_R
float64    latt(3,3)          rows a1, a2, a3 [Å]   (a1x a1y a1z a2x ...)
float64    pos(3, n_atoms)    [Å], Cartesian, atom-major
float64    fermi [eV], s_cut
int32      orb_atom(n_orb)    1-based atom index of each orbital
int32      orb_l(n_orb), orb_mul(n_orb), orb_m(n_orb)   (0-based mul and m; -1 if unknown)
int32      R(3, n_R)          integer lattice coordinates, R-major
then for each R in the same order:
  complex128  H(2n_orb, 2n_orb)   column-major [eV]
  float64     S(n_orb, n_orb)     column-major
  float64     Y(n_orb, n_orb, 3)  column-major [Å]
```
All R of the OpenMX neighbour lists are stored (both R and −R).

## Limitations
- L is atom-centred (on-site only).
- Atom projections (spin, L) are conventions of the non-orthogonal basis.
- The velocity is that of the Hamiltonian projected on the PAO basis (PHP); the position integrals
  are grid-integrated by OpenMX.
- Orbitals with l ≥ 4 are supported except for ohe/oree.

## Tests
- Unit tests (`make -f makefile.gfortran test`, `tests/unit/test_nonorth.f90`) on the synthetic
  models in `tests/files/synthetic_pao` (made by `openmx_scfout.py synthetic --out-dir ... --seed 1`):
  geneigen (both methods), velocity vs finite differences for all v_type, Hermiticity, origin
  independence, curvature vs finite differences, spin algebra and projection sums, the L matrices,
  decoupling of a nearly linearly dependent orbital.
- `tests/openmx_pao/run_equivalence.sh` (also `tests/run_tests.sh openmx_pao`): an orthogonal
  reference model and the same model in a non-orthogonal basis T(R) ⊗ 1 must give the same
  cond (1, 2, 11, 12, 101–104), she, total cisp and formulas 21–23 (agreement ~1e-13); the
  reference with `v_type: dHdk` must equal `wann_model` f_type 0 on the exported `_hr.dat`.
- Validation against real OpenMX data (eigenvalues vs `.Band`, Mulliken moments, optical
  conductivity vs CDDF, comparison with the CWF model) is described in
  [openmx_pao_validation.md](openmx_pao_validation.md).

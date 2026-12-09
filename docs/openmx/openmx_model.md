# OpenMX CWF model — code documentation

The OpenMX model (`model_type: "openmx"`) lets linres read the closest Wannier functions (CWFs)
from OpenMX 4.0 directly from the binary `.CWF.Hop` file. It does not need Wannier90 or any change to OpenMX.

| file | purpose |
|---|---|
| `openmx_model.f90` | Fortran module `openmx_model_mod`, the model itself |
| `python_scripts/openmx_cwf.py` | Python helper: inspect a `.CWF.Hop`, write the json `model` section, run checks |
| `tests/openmx/test_openmx_model.f90`, `build_test.sh` | unit tests of the model |
| `tests/openmx/compare_outputs.py` | Python 3 comparison of linres outputs with reference outputs |
| `tests/files/Pt_omx/`, `tests/out_ref_openmx/Pt_omx/` | regression inputs and reference outputs (Pt) |

User guide: `OPENMX.md`.

---

## 1. What the OpenMX run must provide

| OpenMX setting | why the code needs it |
|---|---|
| `scf.SpinPolarization NC` | `read_hop` stops unless `SpinP_switch = 3` |
| `CWF.Calc on` | writes `<System.Name>.CWF.Hop` |
| `CWF.Guiding.Orbitals AO` | needed for `create_smat` (SHE, CISP, magnetic moments). With `HO`, H and v still work. `MO` files are not supported (section 8). |
| odd `scf.Kgrid` | sets the R-box. If it is even, some R have no −R partner: they are Hermitised and a warning is printed. |

## 2. The `.CWF.Hop` file

Binary, native endianness, written by OpenMX's `Band_DFT_NonCol_CWF.c`. The four blocks follow
each other with nothing between them:

```
int32       atomnum, SpinP_switch, N1, N2, N3, TNum_CWFs
int32       Num_CWFs[atomnum]
float64     tv[3][3]
complex128  Hop[N1][N2][N3][TNum_CWFs*TNum_CWFs]
```

| field | meaning | stored in |
|---|---|---|
| `atomnum` | atoms in the unit cell | `n_atoms` |
| `SpinP_switch` | must be 3 | checked only |
| `N1, N2, N3` | R-box size (= OpenMX `scf.Kgrid`) | `ncell` |
| `TNum_CWFs` | number of CWFs, spin included = matrix size | `n_orb` |
| `Num_CWFs` | CWFs per atom (2 × guiding orbitals), in OpenMX atom order; must add up to `TNum_CWFs` | `num_cwfs` |
| `tv` | lattice vectors in Bohr, row `i` = a_i | `latt_vecs` (Å, column `i` = a_i) |
| `Hop` | H(R), one complex matrix per R, Hartree | `Hr` (eV) |

How `Hop` is laid out:

* The matrices come in loop order `n1` (slowest), `n2`, `n3` (fastest). Box index → lattice vector:
  `R = (n1 − (N1−1)/2, n2 − (N2−1)/2, n3 − (N3−1)/2)`, using integer division as in C.
* Inside one matrix the storage is column-major: element (i, j) is at offset `j*TNum_CWFs + i`. Read into a
  Fortran `buf(n,n)`, this gives `buf(i,j)` directly.
* `Hop(R)(i,j) = <w_i,0|H|w_j,R>`. linres uses `H(k) = Σ_R exp(i k·R) H(R)`. With the default
  placement `"box"` all degeneracy weights are 1 (no Wigner–Seitz weights). With `"shortest"`
  (section 3) every R is moved to its shortest images first.
* CWF order: atom by atom. Within an atom: N orbitals with spin ↑, then the same N orbitals with spin ↓.

Checks in `read_hop`:

* The header values must be reasonable. If they are not (wrong endianness or format), the run stops.
* File size must be `24 + 4·atomnum + 72 + 16·TNum_CWFs²·N1·N2·N3` bytes. This catches a file
  that is cut short (OpenMX stopped, interrupted copy) and a file whose layout differs from the
  one above (e.g. a different OpenMX version).
* `sum(Num_CWFs) == TNum_CWFs`.

Unit conversion uses OpenMX's own constants (`openmx_common.h`), which are private to the module:
`1 Ha = 27.2113845 eV` and `1 Bohr = 0.529177249 Å`. With them, energies match the OpenMX output
exactly. The CODATA values in `constants.f90` would give a mismatch of about 1e-7 relative.

## 3. Input keys

```json
"model": {
  "model_type": "openmx",
  "openmx": {
    "hop_file": "system.CWF.Hop",
    "f_type": 0,
    "guiding": "AO",
    "fermi": -4.66,
    "positions": [[0.0, 0.0, 0.0]],
    "positions_unit": "ang"
  },
  "def_projections": [[1, 2, 3, 4]]
}
```

| key | required | meaning |
|---|---|---|
| `openmx.hop_file` | yes | path to the `.CWF.Hop` file |
| `openmx.f_type` | yes | velocity convention, 0, 1 or 2 (section 4.4) |
| `openmx.positions` | for f_type 1, 2 | atomic positions, one row per atom, in OpenMX order. The number of rows must equal `atomnum`. |
| `openmx.positions_unit` | no | `"ang"` (default), `"a.u."` (Bohr) or `"frac"` |
| `openmx.fermi` | no | Fermi level in eV (OpenMX `ChemP`). It is subtracted from the diagonal of H(R=0), so linres `fermi` values are relative to it. |
| `openmx.guiding` | no | `"AO"` (default), `"HO"` or `"MO"`. Only `"AO"` allows `create_smat`. |
| `openmx.placement` | no | `"box"` (default) or `"shortest"`. `"box"`: every H(R) at the R of the OpenMX box. `"shortest"`: every H(R) at its shortest images R + N·t (N = box size, t in [−2, 2]³); n images within 1e-6 Å of the shortest length each get H(R)/n. Both give the same H(k) on the SCF k-grid. |
| `def_projections` | no | lists of 1-based CWF indices. Each list must contain both spin partners of every orbital in it. |

`model.lattice_vectors` is not used, because the lattice comes from the file. `openmx_cwf.py json`
writes this whole section, with one projection per atom.

## 4. Module `openmx_model_mod`

`type, extends(gen_model) :: openmx_model` implements the generic model interface.

### Public procedures

| procedure | what it does |
|---|---|
| `init` | Calls `read_openmx_input`. On rank 0 calls `read_hop`, then `bcast_data`. Converts positions to Å, calls `setup_orbitals`, builds Cartesian R, shifts E_F, calls `build_half_box`. Rank 0 prints a summary. |
| `create_Hk(k, Hk)` | Full Hermitian H(k) in eV, with k Cartesian in 1/Å. Computes dH/dk in the same pass and caches both. |
| `create_vk(k, vk, ind)` | Velocity in Å/s for the selected `f_type`. If `ind` is given, only that component is filled. Reuses the cached dH/dk when k is unchanged. |
| `create_vk_dk(k, vk_dk)` | `(1/ħ²) ∂²H/∂k_i∂k_j`, used by the Boltzmann formulas. Implemented for f_type 0 and 1; stops for 2. |
| `create_smat(k, smat, atom)` | Pauli matrices σ_x, σ_y, σ_z (no ½) in the CWF basis. If `atom` is absent or 0: whole cell. If `atom > 0`: restricted to projection number `atom`. |
| `def_projs(projs)` | Stores `model.def_projections`, after checking the index range and that spin partners are present. |
| `get_latt_vecs(latt_vecs)` | Lattice vectors in Å, stored as columns. |

### Private helpers

| helper | what it does |
|---|---|
| `read_openmx_input` | reads and validates the `model.openmx.*` keys |
| `read_hop` | reads and checks the binary file (rank 0 only) |
| `fatal(msg)` | prints the error and calls `mpi_abort`, because the other ranks are waiting in a broadcast |
| `bcast_data` | sends the header, `num_cwfs`, R list, lattice vectors and H(R) to all ranks |
| `setup_orbitals` | fills `orb_atom`, `orb_spin`, `orb_partner` and `centers` for every CWF |
| `build_half_box` | reduces the R-box using H(−R) = H(R)† and frees the full `Hr` |
| `fourier_H0(k, nder, res)` | H(k) and its derivatives in one ZGEMM |
| `update_cache(k)` | calls `fourier_H0` with `nder = 1` unless k equals `cache_k` |

### Main data members

| member | content |
|---|---|
| `n_atoms`, `n_orb`, `ncell`, `n_r` | sizes from the header (`n_r = N1·N2·N3`) |
| `num_cwfs(n_atoms)` | CWFs per atom |
| `rpts(3,n_r)`, `rcart(3,n_r)` | R in lattice units and in Å |
| `Hr(n_r,n,n)` | full H(R) in eV; exists only during `init` |
| `n_rh`, `rcart_h`, `Hh(n_rh,n,n)` | the half R-box that is actually used |
| `cache_k`, `cache_H0`, `cache_dH0`, `cache_valid` | H0(k) and dH0/dk for the last k |
| `pos`, `centers`, `orb_atom`, `orb_spin`, `orb_partner` | positions and per-CWF labels |
| `projs`, `projs_defined` | stored projections |

### 4.1 Orbital labels (`setup_orbitals`)

For atom `a` with `num_cwfs(a) = 2N`, the CWFs `off+1 … off+N` are labelled spin ↑ and `off+N+1 … off+2N`
spin ↓. `orb_partner` links each CWF to the same orbital with the other spin (`o ± N`). An odd
`num_cwfs(a)` stops the run. `centers(:,o)` is set to the position of the atom that owns CWF `o`, or
to zero if no positions were given.

### 4.2 Spin operator and projections (`create_smat`, `def_projs`)

`create_smat` builds σ from the labels alone. It does not depend on k:

* σ_z: `+1` on ↑ CWFs, `−1` on ↓ CWFs (diagonal).
* σ_x: `1` between each ↑ CWF and its partner.
* σ_y: `−i` at (↑, ↓) and `+i` at (↓, ↑).

When a projection is selected, only rows and columns of CWFs in that list are filled; everything else is zero.
`def_projs` requires each list to contain both partners, so that the σ_x and σ_y elements of an
orbital are never split between the list and the rest. With one list per atom, this holds automatically.

The spin operator is used by SHE (always the whole cell), CISP (per projection) and `mag_moms.f90`
(per projection).

### 4.3 Fourier transform (`build_half_box`, `fourier_H0`, cache)

**Half box.** `build_half_box` keeps R = 0 and, from each (R, −R) pair, the R whose first non-zero
component is positive. R vectors without a −R partner (only possible in an even box) are also kept. It stores

```
Hh(r) = w_r · H(R_r),   w_r = ½ for R = 0 and for R without partner, otherwise 1
X = Σ_r exp(i k·R_r) Hh(r),   H(k) = X + X†
```

Before freeing `Hr`, it compares every kept pair and warns if `max |H(−R) − H(R)†| > 1e-8 eV`.
This halves both the memory and the work per k-point.

**One ZGEMM.** `fourier_H0` builds a phase matrix `P(n_rh, nc)`:

| columns | factor | result |
|---|---|---|
| 1 | `exp(i k·R)` | H0(k) |
| 2–4 (`nder ≥ 1`) | `i R_j exp(i k·R)` | ∂H0/∂k_x, y, z |
| 5–10 (`nder = 2`) | `−R_a R_b exp(i k·R)` | ∂²H0/∂k_a∂k_b, ab = xx, yy, zz, xy, xz, yz |

`C = Hhᵀ · P` (one `zgemm` over all n² matrix elements). Each column is then completed as `C + C†`. This way H(R) is
read from memory once per k-point. That memory read is what limits the speed.

**Cache.** `create_Hk` calls `update_cache` (`nder = 1`). `create_vk` with the same k uses only
the cached values. `create_vk_dk` always calls `fourier_H0` with `nder = 2`, without the cache.

### 4.4 Velocity (`f_type`)

The same conventions as `wann_model.f90`. Here Δ = c_m − c_n is the difference of the orbital centres.

| f_type | H(k) returned by `create_Hk` | v(k) returned by `create_vk` |
|---|---|---|
| 0 | `H0` | `(1/ħ) ∂H0/∂k` |
| 1 | `exp(i k·Δ) H0_nm` | `(1/ħ) exp(i k·Δ) (∂H0/∂k + iΔ H0)_nm` |
| 2 | `H0` | `(1/ħ) (∂H0/∂k + iΔ H0)_nm` |

With one atom per cell, Δ = 0 and all three are identical.

### 4.5 Units and MPI

* k: Cartesian, 1/Å. Energy: eV. Velocity: Å/s (`hbar` from `constants.f90`). σ has no factor ½.
* Only rank 0 reads the file. After `build_half_box` every rank holds `Hh`, about
  `16 · n_orb² · n_r / 2` bytes.

## 5. Integration into linres

* `input.f90`: `'openmx'` is a valid `model_type`.
* `linres.f90`, `mag_moms.f90`: `use openmx_model_mod` and an `allocate(openmx_model::model)` branch.
  `mag_moms.f90` gets the lattice vectors from `model%get_latt_vecs`, so it works without
  `model.lattice_vectors`.
* `makefile`: `openmx_model.o` is in `objects`. FoBiS finds the module automatically.
* `tests/run_tests.sh`: `Pt_omx` section; `NPROC` sets the number of MPI processes (default 14).

Build:

```bash
source /opt/intel/oneapi/setvars.sh --force
FoBiS.py build -f fobos.local -mode release
```

## 6. Python helper (`python_scripts/openmx_cwf.py`)

It uses the same constants as OpenMX. Library functions: `read_hop`, `parse_out` (ChemP and positions
from the OpenMX `.out`), `hk(hop, kfrac)` (H(k) in eV at fractional k), `orbital_labels`,
`def_projections` and `write_hop`.

| command | purpose |
|---|---|
| `info X.CWF.Hop` | header, CWFs per atom, lattice, R-box, on-site energies, decay of max\|H(R)\| with \|R\| |
| `json X.CWF.Hop --out X.out [--f-type 2]` | prints the linres `model` section |
| `check X.CWF.Hop [--dis X.CWF.Dis_vs_H] [--out X.out]` | H(−R) = H(R)†, and agreement with OpenMX `Dis_vs_H` |
| `eig X.CWF.Hop --k kx ky kz [--out X.out] [--hartree]` | eigenvalues at a fractional k |
| `truncate X.CWF.Hop small.CWF.Hop --ncell 5 5 5` | cuts the R-box to a smaller centred box |

## 7. Tests

### 7.1 Unit tests

```bash
tests/openmx/build_test.sh                 # after a FoBiS release build
mpirun -np 2 tests/openmx/test_openmx_model.x -i input.json
```

`input.json` can be any linres input with an OpenMX model section. The test prints eigenvalues at 4 fixed
fractional k-points and checks:

* `create_vk` against central finite differences of H(k) (f_type 0, 1), and its Hermiticity;
* for any f_type: the trace of v over each degenerate subspace equals the finite-difference
  derivative of the band energies;
* `create_vk_dk` against finite differences of v (f_type 0, 1);
* σ_iσ_j = δ_ij + iε_ijkσ_k, and Hermiticity;
* the sum of the per-projection σ equals the total (only if `def_projections` is given).

### 7.2 Checks against OpenMX

| check | tool |
|---|---|
| eigenvalues vs OpenMX `analysis_cwf_noncol` | `openmx_cwf.py eig`, unit test |
| H(R) vs `.CWF.Dis_vs_H` | `openmx_cwf.py check --dis` |

### 7.3 Regression tests

`tests/files/Pt_omx` holds a Pt model with the R-box cut down to 5³ (`Pt5.CWF.Hop`). Its inputs cover SHE,
conductivity, CISP and conductivity(ω). Because the box is cut, the model is not physical; it is only used to detect changes in the results.

```bash
cd tests && NPROC=4 ./run_tests.sh Pt_omx
python3 openmx/compare_outputs.py test_run out_ref_openmx
```

`compare_outputs.py` prints `max|diff|/max|ref|` per file (below 1e-6 counts as OK).

## 8. Limitations

* Only `SpinP_switch = 3` (non-collinear) files can be read.
* MO guiding is not supported. In an MO file the `Num_CWFs` entries are atom groups and the counts
  can be odd; `setup_orbitals` stops with an explanation when a count is odd. If all counts happen to
  be even, the file is read without an error, but the spin labels are meaningless.
* `create_smat` works only with AO guiding. It assumes every CWF has a pure spin along the OpenMX
  z axis; the small spin mixing that SOC causes in the CWFs is ignored.
* Orbital centres are the positions of the owning atoms.
* `create_vk_dk` is not implemented for f_type 2.
* The linres input file name passed with `-i` can be at most 32 characters (a general linres limit).
* OpenMX has no frozen window: check the CWF bands against DFT before trusting results
  (`.CWF.Band` vs `.Band`).

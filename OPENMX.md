# OpenMX closest Wannier functions in linres (`model_type: "openmx"`)

`openmx_model.f90` reads the binary `filename.CWF.Hop` written by OpenMX 4.0 for a
**non-collinear (+SOC)** calculation with `CWF.Calc on`. OpenMX itself is not modified.

Full code documentation: [docs/openmx/openmx_model.md](docs/openmx/openmx_model.md).

OpenMX results can also be used without Wannierization, directly in the non-orthogonal PAO basis
(`model_type: "openmx_pao"`, any spin treatment, from the `.scfout` file written with
`HS.fileout on`): see [docs/openmx/openmx_pao_model.md](docs/openmx/openmx_pao_model.md).

| | `openmx` (CWF) | `openmx_pao` |
|---|---|---|
| OpenMX output | `.CWF.Hop` (OpenMX 4.0, `CWF.Calc on`) | `.scfout` (`HS.fileout on`, 3.9/4.0) |
| spin | non-collinear only | collinear and non-collinear |
| basis | orthogonal CWFs (energy window) | all PAOs, non-orthogonal |
| velocity | f_type 0, 1, 2 | full (position integrals), centres, dHdk |
| R range | k-grid box (truncated) | true neighbour lists of the PAOs |

## Workflow
1. OpenMX: `scf.SpinPolarization NC`, `scf.SpinOrbit.Coupling on`, **odd** `scf.Kgrid`
   (it sets the R-box of `.CWF.Hop`), `CWF.Calc on`, `CWF.Guiding.Orbitals AO`,
   `CWF.Dis.vs.H on` (for checks), `Band.dispersion on` (gives `.Band` and `.CWF.Band`).
   The window must contain at least `TNum_CWFs` bands at every k (OpenMX stops otherwise).
2. Model part of the json input:
   ```
   python3 python_scripts/openmx_cwf.py json Pt.CWF.Hop --out Pt.out --f-type 2 > model.json
   ```
   Then add a `calculation` section as for any other model.
3. Checks: `openmx_cwf.py info|check|eig`, `tests/openmx/test_openmx_model.x` (see below).

## Input keys
| key | meaning |
|---|---|
| `model.openmx.hop_file` | path to `.CWF.Hop` (required) |
| `model.openmx.f_type` | velocity: 0 = dH/dk, 1 = centres in the phase, 2 = tight-binding v with centres (required) |
| `model.openmx.positions` | atomic positions, one row per atom (required for f_type 1, 2). CWF centre = owning atom |
| `model.openmx.positions_unit` | `"ang"` (default), `"a.u."`, `"frac"` |
| `model.openmx.fermi` | E_F in eV; if given, energies are shifted so that E_F = 0 |
| `model.openmx.guiding` | `"AO"` (default), `"HO"`, `"MO"`; the spin operator is only built for AO |
| `model.openmx.placement` | `"box"` (default): H(R) at the OpenMX box R; `"shortest"`: each H(R) at its shortest images R + N·t, weight 1/n for n equally short images |
| `model.def_projections` | orbital lists (1-based) for atom projections; each must contain both spin partners |

The lattice vectors are taken from the file (`model.lattice_vectors` is not needed).

## Conventions
- `Hop(R)(i,j) = <w_i,0|H|w_j,R>`, stored column-major (`j*N+i`), Hartree; the lattice vectors are in Bohr.
  H(k) = Σ_R e^{ik·R} Hop(R), R = n − (N−1)/2 per direction, no Wigner–Seitz weights (placement `"box"`).
  With `"placement": "shortest"` every box R is moved to its shortest images R + N·t (N = box size,
  t searched in [−2, 2]³, ties within 1e-6 Å), each with Hop(R)/n. Both placements agree on the
  SCF k-grid and differ between its points.
- Units are converted with OpenMX's own constants (27.2113845 eV/Ha, 0.529177249 Å/Bohr), so
  energies and distances match the OpenMX outputs exactly.
- Spin (AO guiding): each atom block is [N orbitals ↑, the same N ↓] along the **global z** axis
  of OpenMX, so no quantisation-axis rotation is applied. σ has no factor 1/2 (linres convention).
- `create_vk_dk` is implemented for f_type 0 and 1 only.
- Performance: H(k) and dH/dk are built in one zgemm over half of the R-box (H(−R) = H(R)†),
  and v(k) is cached for the k of the last `create_Hk`. The cost is limited by memory bandwidth
  and proportional to the R-box size.

## Tests
- `tests/openmx/build_test.sh` builds `test_openmx_model.x` (after a FoBiS build of linres);
  run it as `test_openmx_model.x -i input.json`. It checks the velocity against finite differences,
  Hellmann–Feynman traces, vk_dk, the Pauli algebra, and projection sums.
- `tests/run_tests.sh Pt_omx` runs the regression inputs in `tests/files/Pt_omx` (Pt, 5×5×5 truncated
  R-box). Compare with `python3 tests/openmx/compare_outputs.py tests/test_run tests/out_ref_openmx`.

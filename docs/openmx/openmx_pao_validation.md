# Validation of `openmx_pao` with real OpenMX data

The automated tests (unit tests, `tests/openmx_pao/run_equivalence.sh`) use small synthetic
models. This page lists the checks against real OpenMX calculations (spec §7.3). The checks
in steps 1 and 2 are cheap (seconds, Python only). Steps 3–5 need converged k-meshes and are
expensive.

All scripts are in `python_scripts/openmx_scfout.py` and `tests/openmx_pao/validation/`.
OpenMX inputs need `HS.fileout on`. Steps 1, 4 and 5 also need `Band.dispersion on` and
`CDDF.start on`, as given in each step.

## 1. Eigenvalues vs `.Band`
```
python3 python_scripts/openmx_scfout.py convert System.scfout -o System.pao.bin
python3 python_scripts/openmx_scfout.py band System.pao.bin System.Band [--emax 10]
```
This diagonalizes H(k), S(k) at all k-points of the `.Band` file with the canonical method and
OpenMX's penalty, and prints the largest difference. Exit code 0 if it is below `--tol`
(default 1e-6 eV). Collinear and unpolarized files store the eigenvalues per spin; these are
compared with the sorted spinor eigenvalues.

Done (December 2026): Fe bcc, collinear, OpenMX 3.9, 140 k-points: max difference 1.3e-11 eV.
The Fortran model (`calculation.mode: "bands"`) agrees with the Python eigenvalues to 3e-10 eV.
**To do:** Pt with SOC (non-collinear). No local non-collinear run has a `.Band` file.

## 2. Mulliken moments vs the OpenMX `.out`
```
python3 python_scripts/openmx_scfout.py moments System.pao.bin --nk 12 12 12 --temperature 300
```
Use the `scf.Kgrid` and `scf.ElectronicTemperature` of the run (the grid is OpenMX's: Γ-centred for
odd n, shifted by half a step for even n). Compare with "Mulliken populations" in `System.out`.
The moment is ⟨σ⟩ in μB (up − down).

Done: Fe bcc 12×12×12: 2.155894 μB, OpenMX 2.155894897 μB; N = 15.999996 (16).
**To do:** a non-collinear magnet (e.g. Mn3NiN, NiMnSb with SOC); compare m_x, m_y, m_z per atom.

## 3. Pt: SHE, cond, CISP vs the CWF model
Use the same OpenMX run (`scf.SpinPolarization NC`, `scf.SpinOrbit.Coupling on`, `HS.fileout on`,
`CWF.Calc on`, odd `scf.Kgrid`), then:
```
python3 python_scripts/openmx_scfout.py convert Pt.scfout -o Pt.pao.bin
python3 python_scripts/openmx_cwf.py json Pt.CWF.Hop --out Pt.out --f-type 2 > cwf.json
python3 tests/openmx_pao/validation/make_inputs.py pt Pt.pao.bin --nk 100 --cwf cwf.json
NPROC=6; for f in input_*.json; do mpirun -n $NPROC linres.x -i $f > ${f#input_}.out; done
```
This writes cond (1, 2), she and cisp inputs for the PAO model with v_type full/centres/dHdk,
and for the CWF model. Expected: PAO `full` ≈ CWF, and the CWF results approach the PAO results
as the Wannierization k-mesh (`scf.Kgrid`, which also sets the CWF R-box) grows. `dHdk` differs
for the interband (formula 2) terms. The spin Hall conductivity of Pt (~2000 (ħ/e)(Ω cm)⁻¹ at
small γ) is a sanity check. Compare outputs with `tests/openmx_pao/compare_pair.py a b tol`,
which prints the largest relative difference.

After this passes, add a small regression test `tests/files/Pt_pao/` (small nk, SHE and cond).

## 4. Optical conductivity vs CDDF (collinear, no SOC)
OpenMX input: `scf.SpinPolarization off` or `on`, `scf.SpinOrbit.Coupling off`, `CDDF.start on`,
`CDDF.approach 1`, `CDDF.FWHM 0.2`, `CDDF.maximum_energy 8`, `CDDF.Kgrid n n n`.
```
python3 tests/openmx_pao/validation/make_inputs.py cddf System.pao.bin --nk n --fwhm 0.2 --wmin 0.5 --wmax 6 --nw 12
mpirun -n 6 linres.x -i input_cddf.json > cddf.out
python3 tests/openmx_pao/validation/compare_cddf.py cddf.out System.cd_re System.cd_im
```
Formula 101 (real part) and formula 102 (imaginary part), interband only, are compared with
`.cd_re` and `.cd_im` (S/m, divided by 100 to give (Ω cm)⁻¹). OpenMX uses `CDDF.FWHM` as η in its
kernel (`Calc_optical.c`: `eta = CDDF_FWHM/eV2Hartree`). In linres formula 101, γ is the
half-width of the Lorentzian. So the shapes should agree, and the remaining differences come from
the broadening, intraband and kernel conventions. Do not compare non-collinear runs: OpenMX's
non-collinear optics sums |v^{σσ}|² per spin block only.

## 5. Timing
`tests/perf_baseline.sh` style: run the same `she` input (one γ, one E_F) with the PAO model and
with the CWF model, and compare the "Detailed timings" blocks. The PAO run prints the
eigenproblem statistics at the end (penalized/decoupled k-points, smallest overlap eigenvalue).
The PAO basis is larger than the CWF basis (e.g. Pt s2p2d2f1: 2 × 25 spinor orbitals vs 18 CWFs), and the
R range is that of the PAO neighbour lists, not the k-grid box.

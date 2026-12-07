#!/bin/bash
#--------------------------------------------------------------------------
# Synthetic exact-equivalence test of the openmx_pao model (spec 7.2):
#  - ref.pao.bin (orthogonal) vs trans.pao.bin (same model, non-orthogonal
#    basis): cond (1,2,11,12,101-104), she, total cisp, formulas 21-23
#  - ref.pao.bin with v_type dHdk vs wann_model f_type 0 on ref_hr.dat:
#    cond (1,2,11,12) and formula 21
# The models are tiny (16 bands, nk = 16): a few seconds in total.
#   NPROC=4 ./run_equivalence.sh [path/to/linres.x] [outdir]
#--------------------------------------------------------------------------
cd "$(dirname "$0")"
linres=$(readlink -f ${1:-../../linres.x})
out=${2:-out}
mpicommand="mpirun -n ${NPROC:-4}"
mkdir -p $out
fail=0
for f in input_*.json; do
    name=${f#input_}; name=${name%.json}
    $mpicommand $linres -i $f > $out/$name.out 2>&1 || { echo "linres failed for $f"; fail=1; }
done
for c in cond cond_omega she cisp cond2; do
    python3 compare_pair.py $out/${c}_trans.out $out/${c}_ref.out 1e-8 || fail=1
done
for c in cond cond2; do
    python3 compare_pair.py $out/${c}_refdhdk.out $out/${c}_wann.out 1e-10 || fail=1
done
if [ $fail -eq 0 ]; then echo "openmx_pao equivalence tests PASSED"; else echo "openmx_pao equivalence tests FAILED"; exit 1; fi

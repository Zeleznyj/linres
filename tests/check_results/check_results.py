"""Compare linres test outputs (from tests/run_tests.sh) with reference outputs.

Usage (from anywhere):

    python3 check_results.py OUTDIR REFDIR [-v 0|1|2]

e.g. from tests/:

    python3 check_results/check_results.py test_run out_ref_0.5.0

Materials missing from either directory are skipped.

Requires numpy and xarray. Without installing anything, uv can provide them:

    uv run --with numpy --with xarray python3 check_results/check_results.py test_run out_ref_0.5.0

Exit status is 0 if all checks pass and 1 otherwise.
"""
import argparse
import itertools
import os
import re
import sys

import numpy as np
from numpy.linalg import norm

_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_here, '..', '..', 'python_scripts'))
sys.path.insert(0, _here)
from analyze_res import read_result, read_k_resolved  # noqa: E402
from zero_values import Calc, is_zero  # noqa: E402

MATERIALS = ['GaAs', 'NiMnSb', 'Pt']

# Tolerances on the maximum relative difference
# Values that should be nonzero (and k-resolved arrays): |out-ref|/|ref|.
# Same compiler and build: ~1e-11. ifx vs ifort: up to ~1e-6 (GaAs she,
# formula 12, which is sensitive to eigenvectors of degenerate bands).
TOL_NONZERO = 1e-5
# Values that should be zero are numerical noise (sometimes exactly 0), so
# their difference is measured relative to the largest |ref| in the file.
TOL_ZERO = 1e-7
# For materials without rules in zero_values.py, a value counts as zero if
# |ref| < ZERO_FRAC * (largest |ref| in the file).
ZERO_FRAC = 1e-6


def is_ok(val, tol):
    return 'OK' if val < tol else '!!! BAD !!!'


def clean_files(files):
    """Keep output files: no hidden files, must contain 'out', no .spec files."""
    return [f for f in files
            if not re.match(r'^\..+', f) and 'out' in f and '.spec' not in f]


def list_files(dire):
    if not os.path.isdir(dire):
        return []
    return clean_files([f for f in os.listdir(dire) if os.path.isfile(os.path.join(dire, f))])


def calc_type(fname):
    for key, typ in [('cond_', 'cond'), ('she_', 'she'), ('cisp_', 'cisp'),
                     ('cond2', 'cond2'), ('she2', 'she2'), ('ohe_', 'ohe')]:
        if key in fname.lower():
            return typ
    return None


def summary_stats(name, var):
    print(name)
    if len(var) > 0:
        print(' {0}, {1}, {2}'.format(np.mean(var), np.std(var), np.max(var)))
    else:
        print('empty')


def check_normal(f, outdir, refdir, material, verbosity, oks):
    calc = Calc(material, calc_type(f))

    # Some calculations (e.g. spectrum) write their results to a separate
    # k_resolved file; their stdout then has no tensor output to compare.
    with open(os.path.join(refdir, f)) as fh:
        has_results = 'Unformatted output' in fh.read()
    if not has_results:
        with open(os.path.join(outdir, f)) as fh:
            finished = 'Linres finished' in fh.read()
        print('')
        print('FILE: {0}'.format(f))
        print('no tensor output to compare; calculation finished: {0}'.format('OK' if finished else '!!! BAD !!!'))
        oks.append('OK' if finished else '!!! BAD !!!')
        return
    if verbosity > 1:
        print('')
        print('----------------------------------------')
        print('FILE: {0}'.format(f))

    try:
        res_ref = read_result(dire=refdir, fil=f)
    except Exception as e:
        print('WARNING: problem with reading result from reference file {0}'.format(f))
        print(e)
        oks.append('READ ERROR')
        return
    try:
        res = read_result(dire=outdir, fil=f)
    except Exception as e:
        print('WARNING: problem with reading result from output file {0}'.format(f))
        print(e)
        oks.append('READ ERROR')
        return

    dims = [res[dim].values for dim in res.dims]
    scale = float(np.abs(res_ref.values).max())
    zero_threshold = ZERO_FRAC * scale
    difs, rel_difs = [], []
    difs_zeros, rel_difs_zeros = [], []
    difs_nzs, rel_difs_nzs = [], []

    for c in itertools.product(*dims):
        res_c = res.loc[c]
        try:
            res_c_ref = res_ref.loc[c]
        except KeyError:
            if verbosity > 0:
                print('WARNING: coordinate {0} not present in ref file'.format(c))
            continue
        val = float(res_c.values)
        val_ref = float(res_c_ref.values)
        dif = val - val_ref
        if dif == 0:
            rel_dif = 0.0  # also covers val == val_ref == 0, which would give 0/0
        else:
            with np.errstate(divide='ignore'):
                rel_dif = np.float64(dif) / np.float64(val_ref)
        difs.append(dif)
        rel_difs.append(rel_dif)
        zero = is_zero(calc, c)
        if zero is None:
            zero = abs(val_ref) < zero_threshold
        if zero is not None:
            if zero:
                difs_zeros.append(dif)
                rel_difs_zeros.append(dif / scale if scale > 0 else dif)
            else:
                difs_nzs.append(dif)
                rel_difs_nzs.append(rel_dif)
        if verbosity > 1:
            print('')
            print(res_c.coords)
            print('Zero value: {0}'.format(zero))
            print('output value: {0}'.format(val))
            print('reference value: {0}'.format(val_ref))
            print('absolute difference: {0}'.format(dif))
            print('relative difference: {0}'.format(rel_dif))

    print('')
    if verbosity > 1:
        print('REPORT:')
    print('FILE: {0}'.format(f))
    abs_difs = np.abs(np.array(difs))
    abs_rel_difs = np.abs(np.array(rel_difs))
    abs_difs_zeros = np.abs(np.array(difs_zeros))
    abs_rel_difs_zeros = np.abs(np.array(rel_difs_zeros))
    abs_difs_nzs = np.abs(np.array(difs_nzs))
    abs_rel_difs_nzs = np.abs(np.array(rel_difs_nzs))
    if verbosity > 0:
        print('average, standard deviation, maximum:')
        for name, var in [('difference', abs_difs),
                          ('relative difference', abs_rel_difs),
                          ('difference zero values', abs_difs_zeros),
                          ('difference zero values / max|ref|', abs_rel_difs_zeros),
                          ('difference nonzero values', abs_difs_nzs),
                          ('relative difference nonzero values', abs_rel_difs_nzs)]:
            summary_stats(name, var)
    if len(abs_rel_difs_zeros) > 0:
        ok = is_ok(np.max(abs_rel_difs_zeros), TOL_ZERO)
        oks.append(ok)
        print('maximum difference for zero values (relative to max|ref|): {0}'.format(ok))
        if verbosity > 0 or ok != 'OK':
            print('  (max difference zero values / max|ref|: {0:.3e})'.format(np.max(abs_rel_difs_zeros)))
    else:
        print('maximum difference for zero values (relative to max|ref|): EMPTY')
    if len(abs_rel_difs_nzs) > 0:
        ok = is_ok(np.max(abs_rel_difs_nzs), TOL_NONZERO)
        oks.append(ok)
        print('maximum relative difference for nonzero values: {0}'.format(ok))
        if verbosity > 0 or ok != 'OK':
            print('  (max relative difference nonzero values: {0:.3e})'.format(np.max(abs_rel_difs_nzs)))
    else:
        print('maximum relative difference for nonzero values: EMPTY')


def check_k_resolved(f, outdir, refdir, verbosity, oks):
    try:
        X_ref = read_k_resolved(os.path.join(refdir, f))
    except Exception as e:
        print('WARNING: problem with reading result from reference file {0}'.format(f))
        print(e)
        oks.append('READ ERROR')
        return
    try:
        X_out = read_k_resolved(os.path.join(outdir, f))
    except Exception as e:
        print('WARNING: problem with reading result from output file {0}'.format(f))
        print(e)
        oks.append('READ ERROR')
        return
    print('')
    print('FILE: {}'.format(f))
    if X_ref.shape != X_out.shape:
        print('relative difference: !!! BAD !!! (shape {0} vs reference {1})'.format(X_out.shape, X_ref.shape))
        oks.append('!!! BAD !!!')
        return
    # norm of the difference, not difference of the norms
    rel_dif = norm(X_out.values - X_ref.values) / norm(X_ref.values)
    ok = is_ok(rel_dif, TOL_NONZERO)
    oks.append(ok)
    print('relative difference: {0}'.format(ok))
    if verbosity > 0 or ok != 'OK':
        print('  Reference norm: ', norm(X_ref.values))
        print('  Output norm:    ', norm(X_out.values))
        print('  |out - ref| / |ref|: ', rel_dif)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('outdir', help='The directory in which the output files are located.')
    parser.add_argument('refdir', help='The directory in which the reference output files are located.')
    parser.add_argument('-v', '--verbosity', help='Verbosity level: 0, 1 or 2.', default=0, type=int)
    parser.add_argument('-m', '--materials', nargs='+', default=MATERIALS,
                        help='Materials to check (default: {0}).'.format(' '.join(MATERIALS)))
    args = parser.parse_args()

    oks = []
    for material in args.materials:
        outdir = os.path.join(args.outdir, material)
        refdir = os.path.join(args.refdir, material)
        if not (os.path.isdir(outdir) and os.path.isdir(refdir)):
            print('')
            print('Material: {0} -- skipped (not present in both directories)'.format(material))
            continue
        print('')
        print('Material: ', material)
        ref_files = list_files(refdir)
        out_files = list_files(outdir)
        for f in ref_files:
            if f not in out_files:
                print('WARNING: reference file {0} has no counterpart in the output directory'.format(f))
                oks.append('MISSING')
        for f in sorted(out_files):
            if f not in ref_files:
                print('WARNING: file {0} not present in the ref directory'.format(f))
                continue
            if 'k_resolved' in f:
                check_k_resolved(f, outdir, refdir, args.verbosity, oks)
            else:
                check_normal(f, outdir, refdir, material, args.verbosity, oks)

    print('')
    if oks and set(oks) == {'OK'}:
        print('ALL TESTS OK!')
        return 0
    print('!!! THERE WERE SOME ERRORS !!!')
    return 1


if __name__ == '__main__':
    sys.exit(main())

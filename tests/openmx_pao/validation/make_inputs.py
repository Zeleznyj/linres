#!/usr/bin/env python3
"""Inputs for the validation of openmx_pao against real OpenMX data (docs/openmx/openmx_pao_validation.md).

  make_inputs.py cddf System.pao.bin --nk 40 --fwhm 0.2 --wmin 0.5 --wmax 6 --nw 12
      formulas 101, 102 (collinear run without SOC), to compare with OpenMX CDDF
  make_inputs.py pt System.pao.bin --nk 40 [--cwf cwf_model.json]
      cond (1, 2), she, cisp with the PAO model for v_type full/centres/dHdk;
      with --cwf, the same calculations with the CWF model (the json written by
      python_scripts/openmx_cwf.py json)
Writes input_<name>.json in the current directory.
"""
import argparse
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../../python_scripts'))
import openmx_scfout as om  # noqa: E402


def pao_model(pao, m, v_type='full'):
    return {'model_type': 'openmx_pao',
            'openmx_pao': {'pao_file': os.path.abspath(pao), 'v_type': v_type},
            'def_projections': om.def_projections(m)}


def write(name, calc, model):
    json.dump({'calculation': calc, 'model': model}, open(f'input_{name}.json', 'w'), indent=1)
    print(f'input_{name}.json')


p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument('kind', choices=['cddf', 'pt'])
p.add_argument('pao')
p.add_argument('--nk', type=int, default=40)
p.add_argument('--fwhm', type=float, default=0.2, help='CDDF.FWHM (eV), used as linres gamma')
p.add_argument('--wmin', type=float, default=0.5)
p.add_argument('--wmax', type=float, default=6.0)
p.add_argument('--nw', type=int, default=12)
p.add_argument('--gammas', type=float, nargs='+', default=[0.01, 0.05, 0.1])
p.add_argument('--cwf', help='json with the model section of the CWF (openmx) model')
a = p.parse_args()
m = om.read_pao(a.pao)

if a.kind == 'cddf':
    calc = {'calc': 'cond', 'nk': a.nk, 'gammas': [a.fwhm], 'fermi': 0.0, 'formulas': [101, 102],
            'epsilon': 0.01, 'omegas': {'min': a.wmin, 'max': a.wmax, 'n': a.nw}}
    write('cddf', calc, pao_model(a.pao, m))
else:
    common = {'nk': a.nk, 'gammas': a.gammas, 'fermi': 0.0, 'epsilon': 0.01}
    calcs = {'cond': {'calc': 'cond', 'formulas': [1, 2]},
             'she': {'calc': 'she', 'formulas': [1, 2]},
             'cisp': {'calc': 'cisp', 'formulas': [1, 2], 'projections': [0]}}
    models = {f'pao_{v}': pao_model(a.pao, m, v) for v in ('full', 'centres', 'dHdk')}
    if a.cwf:
        cwf = json.load(open(a.cwf))
        models['cwf'] = cwf.get('model', cwf)
    for cname, c in calcs.items():
        for mname, model in models.items():
            write(f'{cname}_{mname}', dict(common, **c), model)

#!/usr/bin/env python3
"""Writes the json inputs of the synthetic exact-equivalence test (run_equivalence.sh).

ref.pao.bin (orthogonal) and trans.pao.bin (the same model in a non-orthogonal
basis) must give the same cond, she, total cisp and second-order results;
ref.pao.bin with v_type dHdk must equal wann_model f_type 0 on ref_hr.dat for
cond and formula 21.
"""
import json
import sys

sys.path.insert(0, '../../python_scripts')
import openmx_scfout as om  # noqa: E402

DATA = '../files/synthetic_pao/'
ref = om.read_pao(DATA + 'ref.pao.bin')
projs = om.def_projections(ref)
latt = ref['latt'].tolist()

calcs = {
    'cond': {'calc': 'cond', 'formulas': [1, 2, 11, 12], 'epsilon': 0.01},
    'cond_omega': {'calc': 'cond', 'formulas': [101, 102, 103, 104], 'epsilon': 0.01,
                   'omegas': [0.5, 1.5]},
    'she': {'calc': 'she', 'formulas': [1, 2], 'epsilon': 0.01},
    'cisp': {'calc': 'cisp', 'formulas': [1, 2], 'epsilon': 0.01, 'projections': [0]},
    'cond2': {'calc': 'cond', 'formulas': [21, 22, 23], 'temperature': 1000},
}
common = {'nk': 16, 'gammas': [0.1, 0.3], 'fermi': [0.0, 1.5]}


def pao_model(name, v_type='full'):
    return {'model_type': 'openmx_pao',
            'openmx_pao': {'pao_file': DATA + name + '.pao.bin', 'v_type': v_type},
            'def_projections': projs}


def wann_model():
    return {'model_type': 'wann', 'lattice_vectors': latt,
            'wann': {'prefix': DATA + 'ref', 'f_type': 0, 's_type': 1},
            'def_projections': projs}


for cname, c in calcs.items():
    calc = dict(common, **c)
    for mname, model in [('ref', pao_model('ref')), ('trans', pao_model('trans'))]:
        json.dump({'calculation': calc, 'model': model}, open(f'input_{cname}_{mname}.json', 'w'), indent=1)
    if cname in ('cond', 'cond2'):
        calc_w = dict(calc)
        if cname == 'cond2':
            calc_w['formulas'] = [21]
        json.dump({'calculation': calc_w, 'model': pao_model('ref', 'dHdk')},
                  open(f'input_{cname}_refdhdk.json', 'w'), indent=1)
        json.dump({'calculation': calc_w, 'model': wann_model()},
                  open(f'input_{cname}_wann.json', 'w'), indent=1)
print('inputs written')

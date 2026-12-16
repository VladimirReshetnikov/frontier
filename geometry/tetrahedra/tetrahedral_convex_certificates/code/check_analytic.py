#!/usr/bin/env python3
"""Exact combined analytic depth certificate.

The unified rational dual uses the asymmetric-contact report's framework;
sharp centered-variance, affine-pair, and sixteen-vertex certificates use
the sharp-support report's unmodified routines. All acceptance is rational.
The complete finite contact theorem is a separate premise.
"""
from fractions import Fraction as F
from pathlib import Path
import argparse,hashlib,json
from check_diagonals import verify as verify_diagonals
from check_diagonals_independent import audit as audit_diagonals
from certify_sharp_envelope import certify_envelope,certify_pair,certify_vertices
from sharp_independent import audit as audit_sharp


def verify(params,output_dir):
    if not __debug__:raise RuntimeError('Python assertions must remain enabled.')
    output_dir=Path(output_dir);output_dir.mkdir(parents=True,exist_ok=True)
    p={k:F(v) for k,v in params['analytic'].items()}
    diagonal_params=params['diagonals']
    for key in ['theta','beta','e','d','d0']:
        assert F(diagonal_params[key])==p[key],('inconsistent diagonal parameter',key)
    theta,beta,E,e,d,d0,A,b,C,k=(p[x] for x in ['theta','beta','E','e','d','d0','A','b','C','k'])
    assert 1<theta<F(5,3) and 0<d0<d<e<=E
    diagonal=verify_diagonals(diagonal_params)
    assert diagonal['status']=='PASS'
    diagonal_independent=audit_diagonals(params,diagonal)
    assert diagonal_independent['status']=='PASS'
    sharp={
       'envelope':certify_envelope(beta,E,e,d,A,b),
       'pair':certify_pair(beta,e,d,A,b,C,k),
       'vertices':certify_vertices(theta,A,b,C,k,d,d0),
    }
    independent=audit_sharp(sharp)
    assert independent['status']=='PASS'
    # Strict rational lower bounds printed in the manuscript tables.
    coefficient_count=0
    for piece in sharp['envelope']['pieces']:
        for cell in piece['cells']:
            for values in cell['bernstein'].values():
                assert min(map(F,values))>0
                coefficient_count+=len(values)
            assert min(map(F,cell['bernstein']['squared_margin']))>F(21802,10**6)
    pair_floors=[F(16244,10**6),F(136762,10**6),F(724962,10**6)]
    assert len(sharp['pair']['cells'])==len(pair_floors)
    for cell,floor in zip(sharp['pair']['cells'],pair_floors):
        for values in cell['bernstein'].values():
            assert min(map(F,values))>0
            coefficient_count+=len(values)
        assert min(map(F,cell['bernstein']['coordinate_barrier']))>floor
    assert min(F(v['margin']) for v in sharp['vertices']['vertices'])>F(1558,10**6)
    margins={
        'positive_row_product':A-b*d,
        'positive_pair_coefficient':C-k*d,
        'forced_diagonal_deficit':d-d0,
        'vertex_amplification':min(F(v['margin']) for v in sharp['vertices']['vertices']),
    }
    assert all(v>0 for v in margins.values())
    products={
        'diagonal_certificate.json':diagonal,
        'diagonal_independent.json':diagonal_independent,
        'sharp_certificate.json':sharp,
        'sharp_independent.json':independent,
    }
    hashes={}
    for name,value in products.items():
        raw=(json.dumps(value,indent=2)+'\n').encode()
        (output_dir/name).write_bytes(raw)
        hashes[name]=hashlib.sha256(raw).hexdigest()
    summary={
      'status':'PASS',
      'scope':'Exact analytic depth authorization; a complete finite contact theorem remains a separate dependency.',
      'parameters':params,
      'original_depth_strict_lower_bound':str(2+e),
      'positive_margins':{name:str(value) for name,value in margins.items()},
      'counts':{
         'rational_dual_certificates':2,
         'sharp_envelope_intervals':sum(v['leaf_count'] for v in sharp['envelope']['pieces']),
         'affine_pair_intervals':sharp['pair']['leaf_count'],
         'aggregation_vertices':len(sharp['vertices']['vertices']),
         'strictly_positive_polynomial_coefficients':coefficient_count,
      },
      'output_sha256':hashes,
    }
    (output_dir/'analytic_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps({k:v for k,v in summary.items() if k not in ['parameters','output_sha256']},indent=2))
    return summary


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('parameters',type=Path)
    parser.add_argument('--output-dir',type=Path,required=True)
    args=parser.parse_args()
    verify(json.loads(args.parameters.read_text()),args.output_dir)

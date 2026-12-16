#!/usr/bin/env python3
"""Recompute and independently audit the complete new analytic certificate.

Run from any working directory with ordinary Python 3, assertions enabled.
This does not repeat the separately supplied finite contact subdivision.
"""
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO
import json
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from verify_duals_transfer import verify as verify_duals
from verify_boxes import verify as verify_boxes
from audit_boxes import audit as audit_boxes
from audit_duals_transfer import audit as audit_duals


def main():
    if not __debug__:
        raise RuntimeError('Assertions must remain enabled; do not use python -O')
    cfg=HERE/'parameters.json'
    p=json.loads(cfg.read_text())
    duals=verify_duals(p)
    (HERE/'duals_transfer_certificate.json').write_text(json.dumps(duals,indent=2)+'\n')
    print('PASS: three rational duals, contact geometry, and transfer scalars',flush=True)
    with redirect_stdout(StringIO()):
        independent_duals=audit_duals(cfg,HERE/'duals_transfer_certificate.json',HERE/'duals_transfer_independent_audit.json')
    print('PASS: independent dual reconstruction, logarithm enclosure, geometry, and transfer audit',flush=True)
    with redirect_stdout(StringIO()):
        boxes=verify_boxes(cfg,HERE/'boxes_certificate.json')
    print('PASS: sharp product envelope, pair coefficient, and 32 amplification vertices',flush=True)
    with redirect_stdout(StringIO()):
        independent=audit_boxes(cfg,HERE/'boxes_certificate.json',HERE/'boxes_independent_audit.json')
    print('PASS: independent rational interpolation and box audit',flush=True)
    summary={'status':'PASS','target':p['theta'],'upper_cube':duals['upper_cube'],
             'scope':'Complete new analytic proof; finite contact computation is separate.',
             'dual_count':len(duals['diagonal_certificates']),
             'envelope_intervals':sum(x['leaf_count'] for x in boxes['envelope']['pieces']),
             'pair_intervals':boxes['pair']['leaf_count'],
             'vertices':sum(len(x['vertices']) for x in boxes['boxes']),
             'box_margin_lower_bounds':['1648/1000000','2624/1000000'],
             'paired_transfer_margin':duals['transfer']['pair_margin'],
             'independent_box_audit':independent['status'],
             'independent_dual_transfer_audit':independent_duals['status']}
    (HERE/'analytic_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    main()

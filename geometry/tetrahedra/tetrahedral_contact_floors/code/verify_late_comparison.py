#!/usr/bin/env python3
"""Exact comparison with the late cubic-amplification attachment."""
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
import argparse
import json

ROOT = Path(__file__).resolve().parents[1]


def verify(parameters=None):
    report = json.loads((ROOT/'verification/latest_cubic_comparison.json').read_text())
    assert report['status'] == 'PASS'
    old, new = report['old'], report['new']
    assert tuple(F(old[k]) for k in ('Gamma', 'theta', 'upper_cube')) == (
        F(20689,10000), F(13565334,8265625), F(2008546875,4521778))
    assert tuple(F(new[k]) for k in ('Gamma', 'theta', 'upper_cube')) == (
        F(2069,1000), F(8139434,4959375), F(3615384375,8139434))
    if parameters is not None:
        for key in ('Gamma', 'theta', 'upper_cube'):
            assert F(parameters[key]) == F(new[key])
    intervals = []
    for item in (old, new):
        theta, cube = F(item['theta']), F(item['upper_cube'])
        assert cube == 729/theta
        lo, hi = map(F, item['upper_endpoint']['exact_rational'])
        assert lo**3 < cube < hi**3
        assert hi-lo == F(1,10**70)
        assert list(map(F,item['width_above_9_over_2']['exact_rational'])) == [lo-F(9,2),hi-F(9,2)]
        intervals.append((lo,hi))
    (ol,oh),(nl,nh) = intervals
    assert ol > nh > F(9,2)
    assert list(map(F, report['endpoint_decrease']['exact_rational'])) == [ol-nh,oh-nl]
    assert list(map(F, report['interval_width_reduction_percent']['exact_rational'])) == [
        100*(ol-nh)/(ol-F(9,2)),100*(oh-nl)/(oh-F(9,2))]
    changes = report['exact_positive_differences']
    assert F(changes['Gamma_new_minus_old']) == F(new['Gamma'])-F(old['Gamma']) == F(1,10000)
    assert F(changes['theta_new_minus_old']) == F(new['theta'])-F(old['theta']) == F(1168,24796875)
    assert F(changes['cube_old_minus_new']) == F(old['upper_cube'])-F(new['upper_cube']) == F(117299137500,9201178398413)
    finite = ROOT/'finite'
    inventory = {p.relative_to(finite).as_posix():sha256(p.read_bytes()).hexdigest()
                 for p in finite.rglob('*') if p.is_file() and '__pycache__' not in p.parts}
    assert len(inventory) == 146
    encoded = ''.join(inventory[name]+'  '+name+'\n' for name in sorted(inventory))
    assert sha256(encoded.encode()).hexdigest() == report['finite_dependency']['canonical_inventory_sha256']
    return {'status':'PASS', 'exact_threshold_gain':changes['theta_new_minus_old'],
            'exact_cube_decrease':changes['cube_old_minus_new'],
            'finite_files_matching_recorded_late_inventory':len(inventory),
            'root_enclosure_width':'1/10^70',
            'scope':'Exact endpoint and width comparison; current finite bytes match the inventory independently compared with the late attachment.'}


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    result=verify()
    text=json.dumps(result,indent=2)+'\n'
    if args.output:
        args.output.write_text(text)
    print(text,end='')

#!/usr/bin/env python3
"""Independently audit complete primary run manifests and compare per-root counts.

Usage: python3 audit_inherited_records.py REPORT_ROOT [REPORT_ROOT ...]
Each report root must contain code/verify_contacts.cpp and verification/primary.
This audits the inherited records; it does not rerun the finite proof engine.
"""
from pathlib import Path
from hashlib import sha256
import argparse
import json
import re

SOURCE_HASH = '2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b'
PARAMETERS = ['327', '200', '16922', '8192', '16922']
HEADER = (
    'gapdepth 16922/8192 kappa=16922/16922 defect=468627/1000000\n'
    'theta 327/200 D 16922/8192 R<=35343/10000 Q=2^20 Cover'
    ' (635000,509546)/1000000 (509546,635000)/1000000'
    ' (596200,557285)/1000000 (557285,596200)/1000000'
    ' (557400,557400)/1000000\n'
)
CASE = re.compile(r'^pattern (\d+) nodes=(\d+) total=(\d+) defectleaves=(\d+)$', re.M)
PASS = re.compile(
    r'^PASS cases\[(\d+),(\d+)\) nodes=(\d+) good=(\d+) empty=(\d+) '
    r'binary=(\d+) ternary=(\d+) quaternary=(\d+) defectleaves=(\d+) '
    r'maxdepth=(\d+) seconds=([0-9.]+)$', re.M)
COUNT_NAMES = ['nodes', 'good', 'empty', 'binary', 'ternary', 'quaternary', 'defectleaves']


def audit(root):
    root = root.resolve()
    digest = sha256((root / 'code/verify_contacts.cpp').read_bytes()).hexdigest()
    assert digest == SOURCE_HASH
    directory = root / 'verification/primary'
    manifest = json.loads((directory / 'run_manifest.json').read_text())
    assert manifest['source_sha256'] == SOURCE_HASH
    assert manifest['parameters'] == PARAMETERS
    assert sorted(manifest['ranges']) == sorted(
        [rec['start'], rec['end']] for rec in manifest['results'])
    cases = {}
    totals = {name: 0 for name in COUNT_NAMES}
    maxdepth = 0
    receipts = []
    for rec in sorted(manifest['results'], key=lambda x: x['start']):
        assert rec['returncode'] == 0
        data = (directory / rec['log']).read_bytes()
        log_hash = sha256(data).hexdigest()
        assert log_hash == rec['sha256']
        text = data.decode('utf-8')
        assert text.startswith(HEADER)
        assert not any(word in text for word in ['FAIL', 'NODECAP', 'Assertion', 'Segmentation', 'UNRESOLVED'])
        matches = list(PASS.finditer(text))
        assert len(matches) == 1
        m = matches[0]
        assert not text[m.end():].strip()
        first, end, n, g, e, b, t, f, d, depth = map(int, m.groups()[:10])
        assert (first, end) == (rec['start'], rec['end'])
        assert 0 <= first < end <= 125
        assert n == g + e + b + t + f
        assert n == end - first + 2*b + 3*t + 4*f
        assert 0 <= d <= g and 0 <= depth < 90
        previous_n = previous_d = 0
        found = []
        for cm in CASE.finditer(text):
            code, nodes, cumulative, defect = map(int, cm.groups())
            assert code not in cases
            assert nodes > 0 and cumulative - previous_n == nodes
            assert defect >= previous_d
            cases[code] = {'nodes': nodes, 'defectleaves': defect - previous_d}
            previous_n, previous_d = cumulative, defect
            found.append(code)
        assert found == list(range(first, end))
        assert previous_n == n and previous_d == d
        for name, value in zip(COUNT_NAMES, [n, g, e, b, t, f, d]):
            totals[name] += value
        maxdepth = max(maxdepth, depth)
        receipts.append({'range': [first, end], 'file': rec['log'], 'sha256': log_hash})
    assert sorted(cases) == list(range(125))
    assert totals['nodes'] == sum(totals[k] for k in ['good', 'empty', 'binary', 'ternary', 'quaternary'])
    assert totals['nodes'] == 125 + 2*totals['binary'] + 3*totals['ternary'] + 4*totals['quaternary']
    return {
        'root': str(root), 'source_sha256': digest, 'parameters': PARAMETERS,
        'case_count': len(cases), 'unresolved': 0, 'totals': totals,
        'maxdepth': maxdepth, 'cases': cases, 'log_receipts': receipts,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('roots', nargs='+', type=Path)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    reports = [audit(root) for root in args.roots]
    for report in reports[1:]:
        assert report['cases'] == reports[0]['cases']
        assert report['totals'] == reports[0]['totals']
        assert report['maxdepth'] == reports[0]['maxdepth']
    result = {
        'status': 'PASS',
        'scope': 'Complete inherited record/hash/domain-parameter audit; not a new exhaustive traversal.',
        'all_per_case_nodes_and_defect_counts_agree': True,
        'reports': reports,
    }
    if args.output:
        args.output.write_text(json.dumps(result, indent=2) + '\n')
    print('PASS: complete 125-root records, hashes and accounting verified.')
    if len(reports) > 1:
        print('PASS: per-root node and defect counts agree between all supplied records.')
    print(json.dumps(reports[0]['totals'], indent=2))


if __name__ == '__main__':
    main()

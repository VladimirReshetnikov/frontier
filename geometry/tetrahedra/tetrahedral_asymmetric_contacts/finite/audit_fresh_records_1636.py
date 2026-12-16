#!/usr/bin/env python3
"""Audit all newly executed finite roots at theta0=409/250.

This is a source/parameter/coverage/record audit.  The C++ execution, together
with its mathematical and arithmetic justification, supplies leaf validity.
"""
from pathlib import Path
import argparse
import hashlib
import json
import re

ROOT = Path(__file__).resolve().parent.parent
PARAMETERS = ['409','250','16922','8192','16922']
SOURCE_HASH = '2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b'
HEADER = (
    'gapdepth 16922/8192 kappa=16922/16922 defect=469327/1000000\n'
    'theta 409/250 D 16922/8192 R<=35350/10000 Q=2^20 Cover'
    ' (636000,510186)/1000000 (510186,636000)/1000000'
    ' (597100,558049)/1000000 (558049,597100)/1000000'
    ' (558200,558200)/1000000\n')
CASE = re.compile(r'pattern (\d+) nodes=(\d+) total=(\d+) defectleaves=(\d+)')
PASS = re.compile(r'PASS cases\[(\d+),(\d+)\) nodes=(\d+) good=(\d+) empty=(\d+) '
    r'binary=(\d+) ternary=(\d+) quaternary=(\d+) defectleaves=(\d+) '
    r'maxdepth=(\d+) seconds=([0-9.]+)')
NAMES = ['start','end','nodes','good','empty','binary','ternary','quaternary','defectleaves','maxdepth']


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', nargs='?', type=Path,
                        default=ROOT/'verification/fresh_theta1636')
    args = parser.parse_args()
    logs = args.directory.resolve()
    manifest = json.loads((logs/'run_manifest.json').read_text())
    source_hash = hashlib.sha256((ROOT/'finite/verify_contacts.cpp').read_bytes()).hexdigest()
    assert manifest['source_sha256'] == source_hash == SOURCE_HASH
    assert manifest['parameters'] == PARAMETERS
    assert manifest['status'] == 'PASS'
    assert manifest['ranges'] == [[i,i+1] for i in range(125)]
    command = manifest['compiler_command']
    assert '-O3' in command and '-std=c++17' in command
    assert not any('-DNDEBUG' in token for token in command)
    records = sorted(manifest['results'], key=lambda r:r['start'])
    assert len(records) == 125
    rows = []
    for i, record in enumerate(records):
        assert (record['start'],record['end'],record['returncode']) == (i,i+1,0)
        assert record['log'] == f'case_{i:03}.log'
        p = logs/record['log']
        data = p.read_bytes()
        assert hashlib.sha256(data).hexdigest() == record['sha256']
        t = data.decode()
        assert t.startswith(HEADER)
        lines = t[len(HEADER):].splitlines()
        assert len(lines) == 2
        cm, pm = CASE.fullmatch(lines[0]), PASS.fullmatch(lines[1])
        assert cm and pm
        case, nodes, cumulative, defect = map(int, cm.groups())
        assert case == i and nodes == cumulative > 0
        values = pm.groups()
        row = dict(zip(NAMES, map(int, values[:10])))
        assert (row['start'],row['end']) == (i,i+1)
        assert row['nodes'] == nodes and row['defectleaves'] == defect
        assert nodes == sum(row[k] for k in ['good','empty','binary','ternary','quaternary'])
        assert nodes == 1 + 2*row['binary'] + 3*row['ternary'] + 4*row['quaternary']
        assert 0 <= row['defectleaves'] <= row['good'] and row['maxdepth'] < 90
        row.update(file=p.name, sha256=record['sha256'], seconds=float(values[10]))
        rows.append(row)
    totals = {k:sum(row[k] for row in rows) for k in NAMES[2:9]}
    totals['maxdepth'] = max(row['maxdepth'] for row in rows)
    assert totals['nodes'] == 125+2*totals['binary']+3*totals['ternary']+4*totals['quaternary']
    assert totals['nodes'] == sum(totals[k] for k in ['good','empty','binary','ternary','quaternary'])
    result = {
        'status':'COMPLETE FRESH PRIMARY PASS',
        'parameters':PARAMETERS,
        'case_count':125,
        'covered_cases':[0,124],
        'unresolved_cases':0,
        'source_sha256':source_hash,
        'totals':totals,
        'cases':rows,
        'wall_seconds':manifest['seconds'],
        'scope':'Fresh complete exact C++ traversal at the strengthened finite domain; not a proof-assistant formalization.',
    }
    (logs/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k != 'cases'}, indent=2))


if __name__ == '__main__':
    main()

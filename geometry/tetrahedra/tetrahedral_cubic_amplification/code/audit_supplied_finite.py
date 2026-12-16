#!/usr/bin/env python3
"""Fresh independent source-difference, constants, inventory and record audit.

This audits the supplied complete theta0=41/25 computation. It does not
execute the native finite traversal and does not import a supplied auditor.
"""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import argparse
import hashlib
import json
import re

BASE_SHA = '2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b'
SOURCE_SHA = '5c93ff1ff9ad3c61b880094deb7a4962cedebe095cc0f48893b65809935d430c'
MANIFEST_SHA = 'cbd7472fb61ca4d4b498f163352c93327fe2d2ba8666331fd4b35b5faa70c017'
ADDITION = ''' // Additional nonnegative defect weights, tried after the original candidates.
 // These enrich certificate search without changing an acceptance condition.
 if(edges.size()){
  const std::size_t original_count=cs.size();
  for(std::size_t c=0;c<original_count;c++)if(cs[c].mu==0){
   for(I mu:{24,32,40,48,64}){Cand v=cs[c];v.mu=mu;cs.push_back(v);}
  }
 }
'''


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def ceil(x):
    x = F(x)
    return -(-x.numerator // x.denominator)


def main():
    if not __debug__:
        raise SystemExit('Do not disable assertions with Python -O.')
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('finite', type=Path)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    base = args.finite.resolve()
    source = base / 'code/verify_contacts.cpp'
    assert digest(source) == SOURCE_SHA
    text = source.read_text()
    assert text.count(ADDITION) == 1
    normalized = text.replace(ADDITION, '')
    assert hashlib.sha256(normalized.encode()).hexdigest() == BASE_SHA
    assert digest(base / 'sources/verify_contacts_inherited.cpp') == BASE_SHA

    # These are precisely the old zero-multiplier corner vectors.
    vectors = {(1, 1, 1, 1)}
    for i in range(4):
        for special in [0, 1, 3]:
            k = [2] * 4
            k[i] = special
            vectors.add(tuple(k))
    for i, j in combinations(range(4), 2):
        k = [2] * 4
        k[i] = k[j] = 1
        vectors.add(tuple(k))
    assert len(vectors) == 19
    candidates = [(k, mu) for k in vectors for mu in [24, 32, 40, 48, 64]]
    assert len(candidates) == 95
    assert all(0 <= min(k) <= max(k) <= 3 and 0 < mu <= 64
               for k, mu in candidates)

    Q, S, Fscale = 2**20, 6*2**20, 10**6
    theta, D = F(41, 25), F(529, 256)
    rn = 30000
    while F(rn, 10000)**3 < 27*theta:
        rn += 1
    R0 = F(rn, 10000)
    Rhat = F(ceil(Q*R0), Q)
    tau = Rhat**3 / 27
    C = F(ceil(Fscale*(R0-1-D)), Fscale)
    assert rn == 35379
    assert Rhat == F(1854879, 524288)
    assert tau == F(236364902385199757, 144115188075855872) > theta
    assert C == F(235747, 500000)
    assert C-(R0-1-D) == F(1, 4000000)
    assert (1+F(561300, 2*Fscale))**2 >= theta
    assert (1+F(561200, 2*Fscale))**2 < theta
    raw_caps = []
    for low, t, upper in [(561300, F(1, 2), 561200),
                          (600650, F(643, 1000), 512816)]:
        raw = (theta/(1+t*F(low, Fscale))-1)/(1-t)
        assert ceil(Fscale*raw) == upper
        raw_caps.append(dict(lower=low, weight=str(t), raw=str(raw), cap=upper))
    rects = [(640000, 512816), (512816, 640000),
             (600650, 561200), (561200, 600650), (561300, 561300)]
    assert F(rects[0][0], Fscale) == theta-1

    # Independently recompute the expanded termwise main-stage bound.
    corner = 4*F(21, 10)*3*1700
    defect = 27*64*47
    affine = ceil(3*1700+27*64*F(31, 10))
    correction = ceil(F(63, 10)*affine)
    coefficient = int(corner)+defect+correction
    assert (corner, defect, affine, correction, coefficient) == (
        42840, 81216, 10457, 65880, 189936)
    principal = coefficient*Fscale*Q*S**3
    assert principal < 2**126 < 2**127
    assert 64*27*Fscale < 2**63

    records = base / 'verification/primary'
    assert digest(records/'run_manifest.json') == MANIFEST_SHA
    manifest = json.loads((records/'run_manifest.json').read_text())
    assert manifest['status'] == 'PASS'
    assert manifest['source_sha256'] == SOURCE_SHA
    assert manifest['parameters'] == ['41', '25', '16928', '8192', '16928']
    assert manifest['ranges'] == [[i, i+1] for i in range(125)]
    assert len(manifest['results']) == 125
    assert not any('NDEBUG' in str(x) for x in manifest['compiler_command'])
    header0 = 'gapdepth 16928/8192 kappa=16928/16928 defect=471494/1000000'
    header1 = 'theta 41/25 D 16928/8192 R<=35379/10000 Q=2^20 Cover'
    header1 += ''.join(f' ({x},{y})/1000000' for x, y in rects)
    totals = dict(nodes=0, good=0, empty=0, binary=0,
                  ternary=0, quaternary=0, defectleaves=0, maxdepth=0)
    logs = []
    for i, r in enumerate(sorted(manifest['results'], key=lambda r: r['start'])):
        assert (r['start'], r['end'], r['returncode']) == (i, i+1, 0)
        assert r['log'] == f'case_{i:03}.log'
        log = records / r['log']
        assert digest(log) == r['sha256']
        lines = log.read_text().strip().splitlines()
        assert len(lines) == 4 and lines[:2] == [header0, header1]
        p = re.fullmatch(r'pattern (\d+) nodes=(\d+) total=(\d+) defectleaves=(\d+)', lines[2])
        assert p is not None
        pi, pn, pt, pd = map(int, p.groups())
        assert pi == i and pn == pt
        pieces = lines[3].split()
        assert pieces[:2] == ['PASS', f'cases[{i},{i+1})']
        values = dict(item.split('=', 1) for item in pieces[2:])
        values.pop('seconds')
        assert set(values) == set(totals)
        vals = {key: int(value) for key, value in values.items()}
        assert vals['nodes'] == pn and vals['defectleaves'] == pd
        assert vals['nodes'] == vals['good']+vals['empty']+vals['binary']+vals['ternary']+vals['quaternary']
        assert vals['nodes'] == 1+2*vals['binary']+3*vals['ternary']+4*vals['quaternary']
        assert 0 <= vals['defectleaves'] <= vals['good']
        assert vals['nodes'] <= 20000000 and vals['maxdepth'] <= 90
        for key in totals:
            totals[key] = max(totals[key], vals[key]) if key == 'maxdepth' else totals[key]+vals[key]
        logs.append(dict(case=i, sha256=r['sha256']))
    assert totals == dict(nodes=19699686, good=13216949, empty=3492,
                         binary=2833474, ternary=550471, quaternary=3095300,
                         defectleaves=6199808, maxdepth=35)
    assert totals['nodes'] == 125+2*totals['binary']+3*totals['ternary']+4*totals['quaternary']

    # Validate both supplied byte inventories without reading outside the package.
    provenance = json.loads((base/'PROVENANCE.json').read_text())
    provenance_count = 0
    for name, expected in provenance['files_copied_byte_for_byte'].items():
        path = (base/name).resolve()
        assert path.is_relative_to(base) and digest(path) == expected
        provenance_count += 1
    inventory_count = 0
    for line in (base/'SHA256SUMS').read_text().splitlines():
        expected, name = line.split(maxsplit=1)
        path = (base/name.strip().lstrip('*')).resolve()
        assert path.is_relative_to(base) and digest(path) == expected
        inventory_count += 1
    report = dict(status='PASS',
        scope='Fresh independent audit of supplied source difference, exact constants, complete 125-root records, and byte inventories. No native traversal was rerun.',
        source_sha256=SOURCE_SHA, normalized_source_sha256=BASE_SHA,
        manifest_sha256=MANIFEST_SHA,
        parameters=[41,25,16928,8192,16928],
        threshold_values={k:str(v) for k,v in dict(theta0=theta,D0=D,R0=R0,Rhat0=Rhat,tau0=tau,C0=C).items()},
        added_candidate_pairs=len(candidates), corner_vectors=len(vectors),
        cap_rectangles=rects, cap_derivations=raw_caps,
        principal_coefficient=coefficient, principal_envelope=principal,
        complete_supplied_counts=totals, root_count=125, unresolved_cases=0,
        checked_provenance_files=provenance_count, checked_inventory_files=inventory_count,
        logs=logs)
    args.output.write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps({k:report[k] for k in ['status','scope','root_count','complete_supplied_counts','checked_provenance_files','checked_inventory_files']}, indent=2))


if __name__ == '__main__':
    main()

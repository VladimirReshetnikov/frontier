#!/usr/bin/env python3
"""Verify source hashes, exact statement excerpts, and graph references."""
import argparse, csv, hashlib, json, subprocess
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('repository',type=Path);p.add_argument('artifacts',type=Path);a=p.parse_args()
g=json.loads((a.artifacts/'reviewed_graph.json').read_text())
revision=subprocess.check_output(['git','rev-parse','HEAD'],cwd=a.repository,text=True).strip()
assert revision==g['revision'],(revision,g['revision'])
checks=0
for n in g['nodes']:
    f=a.repository/n['path'];raw=f.read_bytes();text=raw.decode()
    assert hashlib.sha256(raw).hexdigest()==n['file_sha256'],n['id']
    excerpt=n['source_statement']
    tail='\n'.join(text.splitlines()[n['line']-1:])
    assert tail.startswith(excerpt),(n['id'],n['path'],n['line'])
    checks+=1
ids={n['id'] for n in g['nodes']}
assert all(e['consumer'] in ids and e['prerequisite'] in ids for e in g['edges'])
modules=list(csv.DictReader((a.artifacts/'module_inventory.csv').open()))
for m in modules:
    assert hashlib.sha256((a.repository/m['path']).read_bytes()).hexdigest()==m['sha256'],m['module']
result={'revision':revision,'reviewed_source_excerpts_verified':checks,'module_hashes_verified':len(modules),'reviewed_edges_well_formed':len(g['edges']),'status':'PASS','limits':'Checks source identity and graph integrity; not theorem correctness, class correctness, or Lean elaboration.'}
(a.artifacts/'source_anchor_checks.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))

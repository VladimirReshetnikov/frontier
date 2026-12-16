#!/usr/bin/env python3
"""Lexical reference import closure + declaration inventory. Not a kernel DAG.
Usage: python import_inventory.py /path/to/RH [output-dir]
The scanner leaves all declarations UNCLASSIFIED: use frontier_nodes.tsv for
reviewed mathematical statements. Handles nested Lean block comments and strings
sufficiently for ordinary imports, but cannot resolve generated declaration names.
"""
import argparse, csv, pathlib, re
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('repository', type=pathlib.Path)
p.add_argument('output',type=pathlib.Path,nargs='?',default=pathlib.Path('reference_inventory'))
a=p.parse_args(); src=a.repository/'grh/Lean/grh/src'; a.output.mkdir(parents=True,exist_ok=True)

def strip_comments(s):
    out=[]; i=0; depth=0; string=False
    while i<len(s):
        if depth:
            if s.startswith('/-',i): depth+=1; out.extend('  '); i+=2
            elif s.startswith('-/',i): depth-=1; out.extend('  '); i+=2
            else: out.append('\n' if s[i]=='\n' else ' '); i+=1
        elif not string and s.startswith('/-',i): depth=1; out.extend('  '); i+=2
        elif not string and s.startswith('--',i):
            j=s.find('\n',i); j=len(s) if j<0 else j; out.extend(' '*(j-i)); i=j
        elif s[i]=='"': string=not string; out.append(s[i]); i+=1
        elif string and s[i]=='\\' and i+1<len(s): out.extend(s[i:i+2]); i+=2
        else: out.append(s[i]); i+=1
    return ''.join(out)

def write(name,header,rows):
    with (a.output/name).open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f,delimiter='\t'); w.writerow(header); w.writerows(rows)

roots=['New.Reduction.MainInequality','New.Reduction.OneSidedBound']
seen=set(); todo=list(roots); edges=[]; inventory=[]; external=set()
pat=re.compile(r'^\s*(?:(?:private|protected|noncomputable|unsafe|partial|local)\s+)*(theorem|lemma|def|abbrev|opaque|axiom|structure|class|inductive|instance)\s+([^\s(:\[{]+)',re.M)
while todo:
    mod=todo.pop()
    if mod in seen: continue
    seen.add(mod); path=src/pathlib.Path(*mod.split('.')).with_suffix('.lean')
    if not path.exists(): external.add(mod); continue
    s=strip_comments(path.read_text(encoding='utf8'))
    for m in re.finditer(r'^\s*(?:public\s+)?(?:meta\s+)?import\s+([^\n]+)',s,re.M):
        for target in m.group(1).split():
            edges.append((mod,target)); todo.append(target)
    for m in pat.finditer(s):
        # Name is lexical, not namespace-resolved; anonymous instances can be missed.
        inventory.append((mod,s.count('\n',0,m.start(2))+1,m.group(1),m.group(2),'UNCLASSIFIED'))
write('module_edges.tsv',['consumer','import'],sorted(set(edges)))
write('declarations.tsv',['module','line','kind','lexical_name','classification'],sorted(inventory))
write('external_modules.tsv',['module'],[(s,) for s in sorted(external)])
print(f'{len(seen)-len(external)} local modules; {len(external)} external/unresolved; {len(inventory)} lexical declarations')

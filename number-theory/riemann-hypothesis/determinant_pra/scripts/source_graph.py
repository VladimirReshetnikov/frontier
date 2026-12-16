#!/usr/bin/env python3
"""Reproducible SOURCE audit, not a Lean elaborator or kernel dependency extractor.

Exact import edges; conservative lexical declaration-reference candidates.  Every
candidate records its evidence, including ambiguity.  Mathlib is a boundary.
Effectivity flags are triage, explicitly not mathematical classifications.
"""
from __future__ import annotations
import argparse, collections, csv, hashlib, json, re, subprocess
from pathlib import Path

DECL = re.compile(r"(?m)^[ \t]*(?:@\[[^\n]*\][ \t]*)?(?:(?:private|protected|noncomputable|unsafe|partial|nonrec)\s+)*(theorem|lemma|def|abbrev|opaque|structure|class|instance|axiom)\s+([^\s:({\[=]+)")
CMD = re.compile(r"(?m)^[ \t]*(namespace|section|end)\b[ \t]*([^\s\n]*)")
TOK = re.compile(r"[A-Za-z_\u0080-\uffff][A-Za-z0-9_'\u0080-\uffff]*(?:\.[A-Za-z_\u0080-\uffff][A-Za-z0-9_'\u0080-\uffff]*)*")

def mask(text):
    """Mask nested comments and strings while preserving offsets and newlines."""
    out=list(text); i=0; depth=0; string=False
    while i<len(text):
        if depth:
            if text.startswith('/-',i):
                out[i:i+2]='  '; depth+=1; i+=2
            elif text.startswith('-/',i):
                out[i:i+2]='  '; depth-=1; i+=2
            else:
                if text[i]!='\n': out[i]=' '
                i+=1
        elif string:
            if text[i]=='\\':
                out[i]=' '; i+=1
                if i<len(text) and text[i]!='\n': out[i]=' '
                i+=1
            elif text[i]=='"': out[i]=' '; string=False; i+=1
            else:
                if text[i]!='\n': out[i]=' '
                i+=1
        elif text.startswith('/-',i): out[i:i+2]='  '; depth=1; i+=2
        elif text.startswith('--',i):
            j=text.find('\n',i)
            if j<0: j=len(text)
            out[i:j]=' '*(j-i); i=j
        elif text[i]=='"': out[i]=' '; string=True; i+=1
        else: i+=1
    return ''.join(out)

def write_csv(path, rows, fields):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(rows)

def main():
    p=argparse.ArgumentParser(); p.add_argument('repository',type=Path); p.add_argument('--out',type=Path,required=True); a=p.parse_args()
    repo=a.repository.resolve(); root=repo/'grh/Lean/grh/src'; a.out.mkdir(parents=True,exist_ok=True)
    rev=subprocess.check_output(['git','rev-parse','HEAD'],cwd=repo,text=True).strip()
    files={'.'.join(x.relative_to(root).with_suffix('').parts):x for x in sorted(root.rglob('*.lean'))}
    texts={m:x.read_text() for m,x in files.items()}; clean={m:mask(s) for m,s in texts.items()}
    imports={m:re.findall(r'(?m)^\s*(?:public\s+)?import\s+([^\n]+)',s) for m,s in clean.items()}
    imports={m:[x for line in lines for x in line.split()] for m,lines in imports.items()}
    def closure(roots):
        seen=set(); stack=list(roots)
        while stack:
            m=stack.pop()
            if m in seen or m not in files: continue
            seen.add(m); stack.extend(imports[m])
        return seen
    root_names=['New.Reduction.MainInequality','New.Reduction.OneSidedBound','Main']
    closures={m:closure([m]) for m in root_names}
    mainset=closures[root_names[0]]
    modrows=[]; imedges=[]; nodes=[]
    for m in sorted(files):
        path=files[m]; raw=texts[m]; cl=clean[m]
        modrows.append({'module':m,'path':str(path.relative_to(repo)), 'lines':len(raw.splitlines()),'bytes':len(raw.encode()),'sha256':hashlib.sha256(raw.encode()).hexdigest(),'in_main_inequality':int(m in mainset),'in_one_sided':int(m in closures[root_names[1]]),'in_Main':int(m in closures['Main'])})
        for d in imports[m]: imedges.append({'from':m,'to':d,'kind':'import','external':int(d not in files)})
        events=sorted([(x.start(),0,x) for x in CMD.finditer(cl)]+[(x.start(),1,x) for x in DECL.finditer(cl)],key=lambda x:(x[0],x[1]))
        stack=[]
        decls=list(DECL.finditer(cl))
        endat={x.start():(decls[i+1].start() if i+1<len(decls) else len(cl)) for i,x in enumerate(decls)}
        for pos,typ,match in events:
            if typ==0:
                cmd,name=match.group(1,2)
                if cmd=='namespace': stack.append(('namespace',name))
                elif cmd=='section': stack.append(('section',name))
                elif stack: stack.pop()
                continue
            kind,name=match.group(1,2); ns='.'.join(n for k,n in stack if k=='namespace')
            full=name[7:] if name.startswith('_root_.') else '.'.join(x for x in (ns,name) if x)
            line=raw.count('\n',0,pos)+1; stop=endat[pos]
            # Stop at the next namespace/section/end command; do not pull it into proof tokens.
            following=CMD.search(cl,match.end(),stop)
            if following: stop=following.start()
            block=raw[pos:stop].rstrip(); cblock=cl[pos:stop]
            split=re.search(r':=|\bwhere\b',cblock)
            sig=block[:split.start()].rstrip() if split else block
            sig=sig[:12000]  # rare pathological macro declarations; exact source always linked
            inf=[w for w in ['PrimePadicIso','PadicPlace','Galois','AbsoluteGalois','IsAlgClosed','AlgebraicClosure','IsCompact','CompactSpace','atTop','Tendsto','Summable','tsum','MeasureTheory','integral','HasDerivAt','HasFDerivAt','Set.range','Classical.choose','Classical.choice'] if w in cblock]
            ana=[w for w in ['ℝ','ℂ','Real.','Complex.',' log ',' exp ','norm','inner','volume','Covolume','HeightLe','IsSpread'] if w in cblock]
            triage='III_review' if inf else ('II_or_III_review' if ana else 'I_candidate')
            ident=f'{m}:{line}:{full}'
            nodes.append({'id':ident,'module':m,'name':full,'kind':kind,'path':str(path.relative_to(repo)),'line':line,'end_line':raw.count('\n',0,stop)+1,'signature':sig,'source_url':f'https://github.com/VladimirReshetnikov/RH/blob/{rev}/{path.relative_to(repo)}#L{line}','in_main_inequality':int(m in mainset),'triage':triage,'flags':','.join(inf or ana),'classification_status':'automatic triage only; see curated graph for reviewed classifications','_tokens':set(TOK.findall(cblock))})
    byname=collections.defaultdict(list)
    for n in nodes:
        byname[n['name'].split('.')[-1]].append(n)
    moduleclosures={m:closure([m]) for m in {n['module'] for n in nodes}}
    edges=[]; ambiguous=[]
    for n in nodes:
        scope=moduleclosures[n['module']]
        for tok in sorted(n['_tokens']):
            suffix=tok.split('.')[-1]
            cand=[x for x in byname.get(suffix,[]) if x['module'] in scope and x['id']!=n['id'] and (x['module']!=n['module'] or x['line']<n['line'])]
            exact=[x for x in cand if x['name']==tok or x['name'].endswith('.'+tok)]
            if exact: cand=exact
            if len(cand)>8:
                ambiguous.append({'from':n['id'],'token':tok,'candidate_count':len(cand),'reason':'more than eight lexical matches; no edge asserted'})
                continue
            for target in cand:
                edges.append({'from':n['id'],'to':target['id'],'token':tok,'kind':'lexical_candidate','candidate_count':len(cand)})
        del n['_tokens']
    write_csv(a.out/'module_inventory.csv',modrows,list(modrows[0]))
    write_csv(a.out/'module_imports.csv',imedges,['from','to','kind','external'])
    write_csv(a.out/'declaration_inventory.csv',[{k:v for k,v in n.items() if k!='signature'} for n in nodes],[k for k in nodes[0] if k!='signature'])
    write_csv(a.out/'declaration_edges_candidates.csv',edges,['from','to','token','kind','candidate_count'])
    write_csv(a.out/'ambiguous_tokens.csv',ambiguous,['from','token','candidate_count','reason'])
    (a.out/'declaration_statements.json').write_text(json.dumps({'revision':rev,'status':'source inventory with signatures, not elaborated theorem types','nodes':nodes},ensure_ascii=False,indent=2))
    summary={'revision':rev,'reference_files_total':len(files),'import_closure_modules':{m:len(s) for m,s in closures.items()},'main_inequality_source_lines':sum(len(texts[m].splitlines()) for m in mainset),'source_declarations_inventory':len(nodes),'main_inequality_source_declarations':sum(n['in_main_inequality'] for n in nodes),'lexical_candidate_edges':len(edges),'ambiguous_tokens_not_asserted':len(ambiguous),'boundaries':['Mathlib and Lean imports not expanded','tactic-generated/typeclass dependencies not extracted','namespace/macro parsing is lexical','automatic triage labels are not reviewed effectivity classes'],'triage_main_inequality':dict(collections.Counter(n['triage'] for n in nodes if n['in_main_inequality']))}
    (a.out/'source_audit_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))

if __name__=='__main__': main()

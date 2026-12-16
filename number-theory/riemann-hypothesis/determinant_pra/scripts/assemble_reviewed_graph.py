#!/usr/bin/env python3
"""Merge the two manually reviewed source slices and render their register.

This does not turn the graph into a kernel dependency graph.  Each edge keeps
its evidence category; all reviewed finite consequences keep their caveats.
"""
import argparse, collections, csv, html, json
from pathlib import Path

p=argparse.ArgumentParser(); p.add_argument('artifacts',type=Path); a=p.parse_args()
root=a.artifacts
core=json.loads((root/'curated_core_graph.json').read_text())
eff=json.loads((root/'effectivity_graph.json').read_text())
inventory={n['path']:n for n in csv.DictReader((root/'module_inventory.csv').open())}
nodes=[]; loc={}; alias={}
for n in core['nodes']:
    item={'id':n['id'],'aliases':[],'name':n['name'],'path':n['path'],'line':n['line'],
          'class':n['classification'],'finite_consequence':n['finite_consequence'],
          'remaining':n['bound_status']+(' '+n['representation_note'] if n['representation_note'] else ''),
          'source_statement':n['source_statement'],'url':n['url'],
          'in_main_inequality_import_closure':inventory[n['path']]['in_main_inequality']=='1',
          'file_sha256':inventory[n['path']]['sha256']}
    nodes.append(item); loc[(item['path'],item['line'])]=item; alias[item['id']]=item['id']
for n in eff['nodes']:
    key=(n['file'],n['line'])
    if key in loc:
        item=loc[key]; item['aliases'].append(n['id']); alias[n['id']]=item['id']
        item['effectivity_finite_consequence']=n['finite_consequence']
        item['effectivity_remaining']=n['missing_obligation']
        if n['source_class']=='iii': item['class']='iii'
    else:
        item={'id':n['id'],'aliases':[],'name':n['declaration_as_written'],'path':n['file'],'line':n['line'],
              'class':n['source_class'],'finite_consequence':n['finite_consequence'],
              'remaining':n['missing_obligation'],'source_statement':n['signature'],
              'url':n['source_url'],'in_main_inequality_import_closure':n['in_main_inequality_import_closure'],
              'file_sha256':inventory[n['file']]['sha256']}
        nodes.append(item); loc[key]=item; alias[item['id']]=item['id']
edges=[]
for n in core['nodes']:
    for d in n['dependencies']:
        edges.append({'consumer':alias[n['id']],'prerequisite':alias[d],'kind':'principal_mathematical_dependency','evidence':'curated core source proof; routine library steps omitted'})
for e in eff['edges']:
    edges.append({**e,'consumer':alias[e['consumer']],'prerequisite':alias[e['prerequisite']]})
seen=set(); edges=[e for e in edges if not ((e['consumer'],e['prerequisite'],e['kind']) in seen or seen.add((e['consumer'],e['prerequisite'],e['kind'])))]
ids={n['id'] for n in nodes}; assert all(e['consumer'] in ids and e['prerequisite'] in ids for e in edges)
for n in nodes:
    n['dependencies']=sorted(set(e['prerequisite'] for e in edges if e['consumer']==n['id']))
data={'revision':core['commit'],'scope':'Reviewed mathematical interface graph, not exhaustive proof-term dependencies. Source classes describe finite consequences with explicit representation qualifications. Supplementary nodes are distinguished from MainInequality imports.',
      'counts':{'nodes':len(nodes),'edges':len(edges),'classes':dict(collections.Counter(n['class'] for n in nodes)),
                'outside_main_import_closure':sum(not n['in_main_inequality_import_closure'] for n in nodes)},
      'nodes':nodes,'edges':edges,'aliases':alias}
(root/'reviewed_graph.json').write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n')
with (root/'reviewed_graph.csv').open('w',newline='') as f:
    fields=['id','aliases','name','path','line','class','in_main_inequality_import_closure','dependencies','finite_consequence','remaining','url']
    w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
    for n in nodes:
        row={k:n[k] for k in fields}
        for k in ['aliases','dependencies']:row[k]=';'.join(row[k])
        w.writerow(row)
with (root/'reviewed_edges.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['consumer','prerequisite','kind','evidence']);w.writeheader();w.writerows(edges)

def tex(s):
    replacements={'\\':r'\textbackslash{}','&':r'\&','%':r'\%','$':r'\$','#':r'\#','_':r'\_','{':r'\{','}':r'\}','~':r'\textasciitilde{}','^':r'\textasciicircum{}',
                  '≤':r'\ensuremath{\le}','≥':r'\ensuremath{\ge}','→':r'\ensuremath{\to}','ℂ':r'\ensuremath{\mathbb C}','ℝ':r'\ensuremath{\mathbb R}','∈':r'\ensuremath{\in}','∞':r'\ensuremath{\infty}','φ':r'\ensuremath{\varphi}','η':r'\ensuremath{\eta}','δ':r'\ensuremath{\delta}','κ':r'\ensuremath{\kappa}','θ':r'\ensuremath{\theta}','Θ':r'\ensuremath{\Theta}','γ':r'\ensuremath{\gamma}','τ':r'\ensuremath{\tau}','π':r'\ensuremath{\pi}','∑':r'\ensuremath{\sum}','−':'-','–':'--','—':'---','’':"'",'“':'``','”':"''"}
    replacements['₀']=r'\ensuremath{{}_0}'
    return ''.join(replacements.get(c,c) for c in str(s))
out=[r'\section{Reviewed statement register}',r'\label{sec:register}',
     f'This register has {len(nodes)} distinct source-location nodes and {len(edges)} principal or explicitly qualified dependency edges. The JSON contains exact source headers. The classes apply with the representation qualifications below; this is not an exhaustive elaborated proof graph.',
     r'\begingroup\small\raggedright']
for n in nodes:
    name=n['name'].replace('star_inequality: selected independent family','Selected independent family').replace('₀','_0')
    out.append(r'\subsubsection*{'+tex(n['id'])+' ('+n['class']+')}')
    out.append(r'\href{'+n['url']+r'}{\nolinkurl{'+name+r'}}\par')
    out.append(r'{\footnotesize\nolinkurl{'+n['path']+r'}'+f", line {n['line']}. "
               +('Main import.' if n['in_main_inequality_import_closure'] else 'Outside main import.')+r'\par}')
    out.append(r'\textbf{Finite consequence.} '+tex(n['finite_consequence'])+r'\par')
    out.append(r'\textbf{Remaining obligation.} '+tex(n['remaining'])+r'\par')
    if n['dependencies']:out.append(r'\textbf{Prerequisites.} '+', '.join(n['dependencies'])+r'.\par')
out += [r'\endgroup']
(root/'reviewed_graph_appendix.tex').write_text('\n'.join(out)+'\n')

cards=[]
for n in nodes:
    e=html.escape
    dep=' '.join(f'<a href="#{d}">{d}</a>' for d in n['dependencies']) or 'Local/finite inputs; see description'
    cards.append(f'''<article id="{n['id']}" data-class="{n['class']}" data-supp="{int(not n['in_main_inequality_import_closure'])}">
<h2><span class="badge {n['class']}">{n['id']} · ({n['class']})</span> {e(n['name'])}</h2>
<p class="source"><a href="{n['url']}">{e(n['path'])}:{n['line']}</a> · {'Main import closure' if n['in_main_inequality_import_closure'] else 'Supplementary / outside main import closure'}</p>
<p><b>Finite consequence.</b> {e(n['finite_consequence'])}</p><p><b>Remaining obligation.</b> {e(n['remaining'])}</p>
<p><b>Prerequisites.</b> {dep}</p><details><summary>Exact source header</summary><pre>{e(n['source_statement'])}</pre></details></article>''')
page='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Determinant branch: reviewed statement map</title><style>
body{font:16px/1.55 system-ui,sans-serif;background:#f3f5f7;color:#142235;margin:0}header{background:#123047;color:white;padding:36px max(24px,calc((100vw - 1050px)/2));}header p{max-width:1000px}main{max-width:1050px;margin:auto;padding:24px}nav{position:sticky;top:0;background:#f3f5f7;padding:16px 0;display:flex;gap:12px;flex-wrap:wrap}input,select{font:inherit;padding:10px;border:1px solid #bcc8d3;border-radius:6px}input{flex:1;min-width:240px}article{background:white;border:1px solid #dbe2e8;border-radius:9px;padding:22px;margin:18px 0;scroll-margin-top:100px}h1{font-size:32px;line-height:1.2}h2{font-size:19px;overflow-wrap:anywhere}.source{font-size:13px;overflow-wrap:anywhere}a{color:#115992}header a{color:#cfeeff}pre{white-space:pre-wrap;overflow-wrap:anywhere;background:#f7f8fa;padding:15px;font:13px/1.5 ui-monospace,monospace}.badge{display:inline-block;font-size:13px;border-radius:4px;padding:3px 7px;margin-right:6px}.i{background:#dcf0e4}.ii{background:#fff1c2}.iii{background:#f8dfe0}summary{cursor:pointer;font-weight:600}#count{font-size:14px;color:#435568}@media print{nav{display:none}article{break-inside:avoid}header{color:#142235;background:white}}</style>
<header><h1>The determinant branch in PRA</h1><p>Reviewed statement map and finite consequences. Pinned revision: <code>161683ec208cf08df64e35d3e159e0d74dd7407f</code>.</p><p>This is a curated mathematical interface graph, not a kernel dependency extraction. (i) finite arithmetic after the stated data are supplied; (ii) explicit approximation route; (iii) a production or effectivity boundary. No classification proves an unconditional PRA derivation.</p></header><main><nav><input id="q" placeholder="Search a theorem, file, obligation, or node ID" aria-label="Search nodes"><select id="cls" aria-label="Class"><option value="">All classes</option><option value="i">(i) Finite arithmetic</option><option value="ii">(ii) Explicit approximation</option><option value="iii">(iii) Production boundary</option></select><select id="scope" aria-label="Scope"><option value="">All source nodes</option><option value="0">Main import closure</option><option value="1">Outside main import closure</option></select></nav><p id="count"></p>'''+''.join(cards)+'''</main><script>
const q=document.querySelector('#q'),c=document.querySelector('#cls'),s=document.querySelector('#scope'),cards=[...document.querySelectorAll('article')];function filter(){let n=0;for(const el of cards){const ok=(!c.value||el.dataset.class===c.value)&&(!s.value||el.dataset.supp===s.value)&&el.textContent.toLowerCase().includes(q.value.toLowerCase());el.hidden=!ok;if(ok)n++;}document.querySelector('#count').textContent=`${n} of ${cards.length} reviewed source nodes shown`;};q.addEventListener('input',filter);c.addEventListener('change',filter);s.addEventListener('change',filter);filter();</script></html>'''
(root.parent/'statement_map.html').write_text(page)
print(json.dumps(data['counts'],indent=2))

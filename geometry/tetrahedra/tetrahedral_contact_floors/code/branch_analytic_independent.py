#!/usr/bin/env python3
"""Independent rational reconstruction of moving-floor branch certificates.

No primary branch checker is imported. Bernstein arrays are recovered by
exact rational interpolation; all geometric links and vertices are rebuilt.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json,sys
from sharp_independent import audit_envelope,audit_pair

def require(condition,message):
    if not condition:raise ValueError(message)

def inspect_vertices(rec,ep,pp,lower):
    p={k:F(v) for k,v in rec['params'].items()}
    theta,A,b,C,k,d,ell=[p[x] for x in ['theta','A','b','C','k','d','ell']]
    for name in ['A','b','C','k','d']:require(p[name]==pp[name],'pair-vertex link '+name)
    require(ell==ep['ell'] and 0<d<ell and theta>0,'coordinate barrier and shift')
    lower=list(map(F,lower));require(lower==list(map(F,rec['lower'])),'lower deficit bounds')
    require(len(lower)==4 and all(0<=a<=d for a in lower),'closed box')
    require(C-k*d>0 and A-b*d>0,'positive factors on whole box')
    vertices=list(product(*[(a,d) for a in lower]));require(len(rec['vertices'])==rec['vertex_count']==16,'all sixteen vertices')
    margins=[]
    for v,r in zip(vertices,rec['vertices']):
        require(v==tuple(map(F,r['vertex'])),'vertex identity')
        U=[]
        for i in range(4):
            j,h,l=[x for x in range(4) if x!=i]
            second=v[j]*v[h]+v[j]*v[l]+v[h]*v[l]
            U.append(A-b*v[i]+(C-k*v[i])*(v[j]+v[h]+v[l])+(ell-d)*second+v[j]*v[h]*v[l])
        require(U==list(map(F,r['U'])) and min(U)>0,'full vertex factors')
        margin=16*U[0]*U[1]*U[2]*U[3]-theta**4
        require(margin==F(r['margin']) and margin>0,'strict vertex product');margins.append(margin)
    require(min(margins)==F(rec['minimum_margin']),'minimum margin')
    return dict(status='PASS',vertices=16,minimum_margin=str(min(margins)))

def verify(data,geometry):
    if not __debug__:raise RuntimeError('Run without -O: assertions are proof acceptance checks.')
    expected=[(i,c,b) for i,c in enumerate(geometry['cells']) for b in c['branches']]
    require(len(data['cases'])==len(expected),'complete analytic case coverage')
    outputs=[];ecache={};pcache={}
    for rec,(i,cell,branch) in zip(data['cases'],expected):
        require(rec['band']==i and rec['kind']==branch['kind'],'case identity')
        require(rec['interval']==[cell['lo'],cell['hi']],'interval identity')
        c=rec['certificate'];p={k:F(v) for k,v in c['parameters'].items()}
        for name in ['theta','beta','e']:require(p[name]==F(geometry[name]),'global '+name)
        require(p['d']==F(branch['common']['d']),'geometric common diagonal')
        d=p['d'];d0=F(branch['special0']['d']);d1=F(branch['special1']['d']) if branch['kind']=='high' else d
        lower=[max(F(0),d-d0),max(F(0),d-d1),F(0),F(0)]
        require(lower==list(map(F,branch['deficit_lower'])),'geometric deficit box')
        ek=json.dumps(c['envelope'],sort_keys=True)
        if ek not in ecache:ecache[ek]=audit_envelope(c['envelope'])
        ep,ea=ecache[ek]
        for name in ['beta','E','e','d','A','b','ell']:require(ep[name]==p[name],'envelope '+name)
        require(ep['u']==p['upper'],'upper coordinate barrier')
        pk=json.dumps(c['pair'],sort_keys=True)
        if pk not in pcache:pcache[pk]=audit_pair(c['pair'],ep)
        pp,pa=pcache[pk]
        for name in ['beta','e','d','A','b','C','k']:require(pp[name]==p[name],'pair '+name)
        require(F(c['vertices']['params']['theta'])==p['theta'],'vertex target')
        va=inspect_vertices(c['vertices'],ep,pp,lower)
        outputs.append(dict(band=i,kind=branch['kind'],envelope=ea,pair=pa,vertices=va))
    return dict(status='PASS',scope='Independent exact interpolation, geometry links, and complete row expansions',bands=len(geometry['cells']),branches=len(outputs),vertices=16*len(outputs),unique_envelopes=len(ecache),unique_pairs=len(pcache),envelope_cells=sum(sum(v['cells'] for v in x['envelope']['pieces']) for x in outputs),pair_cells=sum(x['pair']['cells'] for x in outputs),minimum_vertex_margin=str(min(F(x['vertices']['minimum_margin']) for x in outputs)),records=outputs)

if __name__=='__main__':
    import argparse
    pa=argparse.ArgumentParser();pa.add_argument('certificate');pa.add_argument('geometry');pa.add_argument('--output');args=pa.parse_args()
    result=verify(json.loads(Path(args.certificate).read_text()),json.loads(Path(args.geometry).read_text()))
    if args.output:Path(args.output).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='records'},indent=2))

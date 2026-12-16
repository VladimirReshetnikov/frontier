#!/usr/bin/env python3
"""Independent geometry/analytic/scalar interface audit, using fractions only.

Floor families are reconstructed as maxima of explicit affine functions of
actual L. This complements, rather than replaces, the dual and Bernstein
polynomial replay checkers. No primary checker is imported.
"""
from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter
from math import prod
from pathlib import Path
import argparse,json,hashlib

def need(x,label):
    if not x:raise ValueError(label)

def affine_floors(theta,A,B,s):
    t=lambda x:min(F(1),theta/(1+x))
    fa=1+A-2*t(A);ga=1+A-theta
    common=[(F(0),F(0)),(F(1),-2*B-theta)]
    deep=common+[(F(0),ga),(F(1,3),F(2,3)-theta),
                 (F(0),fa),(F(1),fa-1-3*B)]
    if s is None:return {'base':[common,deep]}
    lowcommon=common+[(F(1),-B-s-theta)]
    lowdeep=deep+lowcommon+[(F(0),ga),(F(1),ga-1-B-2*s),
                          (F(0),fa),(F(1),fa-1-B-2*s)]
    gs=1+s-theta;fs=1+s-2*t(s)
    second=common+[(F(0),gs),(F(1),gs-1-3*B),(F(0),fs),(F(1),fs-1-3*B)]
    return {'low':[lowcommon,lowdeep],'high':[common,deep,second]}

def verify(geo,ana,scalar,finite):
    beta,e,theta=map(F,(geo['beta'],geo['e'],geo['theta']))
    need((beta,e,theta)==(F(13,5),F(69,1000),F(8139434,4959375)),'frozen target')
    need(geo['floor_mode']=='nondecreasing 1-Lipschitz floors evaluated at Lstar','floor semantics')
    L=3+e;D=2+e;mg=F(geo['global_diagonal']['M'])
    need(mg>0 and mg*mg>=3*theta,'global cap')
    cells=geo['cells'];need(len(cells)==29,'29 covering bands')
    expected=[];kindcounts=Counter();clips=[];floor_count=0
    distinct={json.dumps(geo['global_diagonal'],sort_keys=True)}
    for i,cell in enumerate(cells):
        A,B=map(F,(cell['lo'],cell['hi']))
        need((A,B)==(F(20+i,40),F(21+i,40)),'closed band coverage')
        s=None if cell['threshold'] is None else F(cell['threshold'])
        need(s is None or s>=0,'threshold range')
        kinds=['base'] if s is None else ['low']+(['high'] if s<B else [])
        need([b['kind'] for b in cell['branches']]==kinds,'closed second-depth coverage')
        t=lambda x:min(F(1),theta/(1+x))
        capc=min(1+B,mg)
        points=[A,B]+([D/2] if A<=D/2<=B else [])
        capd=max(min(a,D-a)+t(a) for a in points)
        caps={'base':[capc,capd]}
        if s is not None:
            caps.update(low=[capc,min(capd,s+t(A))],high=[capc,capd,min(capc,B+t(s))])
        families=affine_floors(theta,A,B,s)
        for branch in cell['branches']:
            kind=branch['kind'];kindcounts[kind]+=1
            names=['common','special0']+(['special1'] if kind=='high' else [])
            ds=[]
            for name,cap,family in zip(names,caps[kind],families[kind]):
                c=branch[name];ds.append(F(c['d']))
                need(F(c['beta'])==beta and F(c['e'])==e,'dual parameter link')
                need(F(c['M'])>=cap,'valid uniform cap '+name)
                need(all(0<=slope<=1 for slope,offset in family),'monotone 1-Lipschitz floor')
                endpoint=max(slope*L+offset for slope,offset in family)
                need(0<=F(c['rho'])<=endpoint,'valid clipped endpoint floor '+name)
                need(0<F(c['d'])<e,'positive diagonal bound')
                floor_count+=1;distinct.add(json.dumps(c,sort_keys=True))
            d=ds[0]
            lower=[max(F(0),d-ds[1]),max(F(0),d-ds[2]) if kind=='high' else F(0),F(0),F(0)]
            need(lower==list(map(F,branch['deficit_lower'])),'clipped deficit box')
            need(all(0<=x<=d for x in lower),'nonempty deficit domain')
            if ds[1]>d:clips.append({'band':i,'kind':kind,'raw_special':str(ds[1]),'common':str(d),'effective_deficit':'0'})
            expected.append((i,cell,branch,d,lower))
    need((1+F(cells[-1]['hi']))**2>=3*theta,'terminal elementary cap coverage')
    need(kindcounts==Counter(base=7,low=22,high=22),'7 base and 44 split cases')
    need(len(distinct)==94,'94 distinct active duals')
    need(len(ana['cases'])==len(expected)==51,'51 analytic cases')
    for name in ['theta','beta','e']:need(F(ana[name])==F(geo[name]),'analytic top parameter')
    minmargin=None;critical=None;vertex_count=0
    for rec,(i,cell,branch,d,lower) in zip(ana['cases'],expected):
        need((rec['band'],rec['kind'],rec['interval'])==(i,branch['kind'],[cell['lo'],cell['hi']]),'analytic case identity')
        c=rec['certificate'];p={k:F(v) for k,v in c['parameters'].items()}
        for name in ['theta','beta','e']:need(p[name]==F(geo[name]),'analytic parameter')
        need(p['d']==d and e<=p['E'] and 0<d<e,'branch-specific common shift')
        ep={k:F(v) for k,v in c['envelope']['params'].items()}
        pp={k:F(v) for k,v in c['pair']['params'].items()}
        vp={k:F(v) for k,v in c['vertices']['params'].items()}
        for name in ['beta','E','e','d','A','b','ell']:need(ep[name]==p[name],'row envelope link '+name)
        need(ep['u']==p['upper'],'row upper barrier')
        for name in ['beta','e','d','A','b','C','k']:need(pp[name]==p[name],'pair link '+name)
        for name in ['theta','A','b','C','k','d','ell']:need(vp[name]==p[name],'vertex link '+name)
        A,b,C,k,ell=[p[x] for x in ['A','b','C','k','ell']]
        need(b>=0 and k>=0 and ell>d and A-b*d>0 and C-k*d>0,'positive row factors')
        need(list(map(F,c['vertices']['lower']))==lower,'analytic deficit link')
        verts=list(product(*[(x,d) for x in lower]));stored=c['vertices']['vertices']
        need(len(stored)==c['vertices']['vertex_count']==16,'sixteen full box vertices')
        margins=[]
        for v,r in zip(verts,stored):
            need(tuple(map(F,r['vertex']))==v,'vertex enumeration')
            U=[]
            for j in range(4):
                other=[v[h] for h in range(4) if h!=j]
                U.append(A-b*v[j]+(C-k*v[j])*sum(other)+(ell-d)*sum(x*y for x,y in combinations(other,2))+prod(other))
            margin=16*prod(U)-theta**4
            need(U==list(map(F,r['U'])) and margin==F(r['margin']) and margin>0,'full row expansion and strict margin')
            margins.append(margin);vertex_count+=1
        need(min(margins)==F(c['vertices']['minimum_margin']),'case minimum')
        if minmargin is None or min(margins)<minmargin:
            minmargin=min(margins);critical={'band':i,'kind':branch['kind'],'interval':[cell['lo'],cell['hi']]}
    need(vertex_count==816,'816 vertices')
    sp={k:F(v) for k,v in scalar['parameters'].items()}
    need(sp['e']==e and sp['theta']==theta and sp['Gamma']==2+e,'analytic-scalar interface')
    need(sp['theta0']==F(41,25) and sp['D0']==F(529,256),'selected finite base')
    need(theta==F(2,3)+(2+e)/sp['D0']*(sp['theta0']-F(2,3)),'exact pair endpoint')
    need(F(scalar['margins']['paired_excursion'])==0,'paired scalar equality')
    ff=finite['finite_alternative']
    for key,alias in [('theta0','theta'),('D0','D'),('R0','R'),('Rhat0','Rhat'),('tau0','tau'),('C0','C')]:
        need(sp[key]==F(ff[alias]),'finite threshold link '+key)
    return {'status':'PASS','scope':'Independent affine-floor reconstruction, closed case coverage, clipped branch shifts, 816 full row vertices, and scalar/finite interfaces. Dual and Bernstein replays remain separate checks.',
            'bands':29,'case_counts':dict(kindcounts),'cases':51,'distinct_active_duals':94,
            'floor_occurrences_checked':floor_count,'clipped_special_bounds':clips,
            'vertices':vertex_count,'minimum_vertex_margin':str(minmargin),'critical_case':critical,
            'theta':str(theta),'e':str(e),'upper_cube':str(sp['upper_cube'])}

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('geometry',type=Path);p.add_argument('analytic',type=Path)
    p.add_argument('scalar',type=Path);p.add_argument('finite',type=Path)
    p.add_argument('--output',type=Path)
    a=p.parse_args();paths=[a.geometry,a.analytic,a.scalar,a.finite]
    result=verify(*[json.loads(x.read_text()) for x in paths])
    result['input_sha256']={x.name:hashlib.sha256(x.read_bytes()).hexdigest() for x in paths}
    if a.output:a.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

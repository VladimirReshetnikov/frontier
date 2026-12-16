#!/usr/bin/env python3
"""Exact analytic certificate with a dichotomy in the second-largest depth.

All proof comparisons use rational arithmetic; numerical discovery fields,
if present in the parameter JSON, are ignored. The finite theorem is a
separate premise. Requires standard Python 3, with assertions enabled.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
import argparse, hashlib, json, math, sys

from certify_sharp_envelope import certify_envelope, certify_pair
from sharp_independent import audit_envelope, audit_pair


def string_tree(value):
    if isinstance(value,F):return str(value)
    if isinstance(value,dict):return {k:string_tree(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)):return [string_tree(v) for v in value]
    return value


def coordinate_ratio(beta,s,t):
    v=(s-t)/2
    return (1+beta*s/3)**3*t*v*v/((1+beta*t)*(1+beta*v)**2)


def geometric_weights(theta,e,lo,hi,B,branch,kind):
    """Reconstruct the upper cap and the nondecreasing 1-Lipschitz lower cap.

    The original depths are ordered alpha_0=a >= alpha_1=b >= others.
    The profile has a in [lo,hi]; low means b<=B and high means b>=B.
    """
    assert branch in ('low','high') and kind in ('all','special','second')
    assert F(1,2)<=lo<hi and hi<F(3,2) and B>=0
    L=3+e; Gamma=2+e
    def q(t):return min(F(1),theta/(1+t))
    def h(t):return min(theta,2*theta/(1+t))
    def truncate(x):return min(F(1,2),max(F(0),x))
    if kind=='all':
        M=1+hi
        bmax=min(hi,B) if branch=='low' else min(hi,Gamma-lo)
        lower=lambda s:truncate(s-hi-bmax-theta)
        details=dict(second_depth_upper=bmax)
    elif kind=='special':
        pivot=min(hi,max(lo,Gamma/2))
        old_M=min(pivot,Gamma-pivot)+q(pivot)
        M=min(old_M,B+q(lo)) if branch=='low' else old_M
        def lower(s):
            bounds=[F(0),1+lo-h(lo),s-2*hi-h(hi)]
            if branch=='low':bounds.append(s-2*B-h(lo))
            return truncate(max(bounds))
        details=dict(original_upper=old_M,unimodal_maximizer=pivot)
    else:
        assert branch=='high' and lo>=B
        bmax=min(hi,Gamma-lo)
        assert bmax>=0
        M=hi+q(B)
        lower=lambda s:truncate(max(F(0),1+B-h(B),s-hi-bmax-h(bmax)))
        details=dict(second_depth_upper=bmax)
    m0=lower(F(3));m=lower(L)
    assert 0<=m0<=m<=F(1,2) and m-m0<=e
    assert M>0 and M<3 and F(3)-M-m0>0
    w=[M,L-M-m,m]
    assert min(w)>=0 and sum(w)==L
    return w,dict(M=M,m_at_3=m0,m_at_Lstar=m,Lstar=L,**details)


def diagonal_certificate(beta,e,d,w,t,ell,upper):
    beta,e,d=map(F,(beta,e,d));w=list(map(F,w));t=list(map(F,t));L=3+e
    assert beta>0 and 0<=d<e and sum(w)==L and min(w)>=0
    assert len(w)==len(t)==3 and min(t)>0
    assert 0<ell<L/3<upper<L
    assert coordinate_ratio(beta,L,ell)<1 and coordinate_ratio(beta,L,upper)<1
    aa=[w[j]/t[j]**2 for j in range(3)]
    bb=[1/(t[j]*(1+beta*t[j])) for j in range(3)]
    det=aa[0]*bb[2]-aa[2]*bb[0]
    assert det>0
    mu=(bb[2]-bb[0])/det;nu=(aa[0]-aa[2])/det
    assert mu>0 and nu>0
    monotonicity=1-mu/ell+nu*beta/(1+beta*L/3)
    assert monotonicity>0
    eps=[1-mu*aa[j]-nu*bb[j] for j in range(3)]
    eta=sum(eps[j]*((ell if eps[j]>=0 else upper)-t[j]) for j in range(3))
    T=math.prod((1+beta*x)/x for x in t)/(1+beta*(L-d)/3)**3
    C=sum(t)+mu*sum(w[j]/t[j] for j in range(3))+eta-(L-d)-mu*(3-beta*d)
    margin=C+nu*(1-1/T)
    assert T>0 and margin>0, ('dual',float(margin))
    return dict(status='PASS',d=d,weights=w,tangent=t,mu=mu,nu=nu,
                epsilon=eps,eta=eta,T=T,C=C,margin=margin,L_monotonicity_margin=monotonicity,
                coordinate_lower_margin=1-coordinate_ratio(beta,L,ell),
                coordinate_upper_margin=1-coordinate_ratio(beta,L,upper))


def vertex_certificate(theta,A,b,C,k,d,caps,ell):
    theta,A,b,C,k,d,ell=map(F,(theta,A,b,C,k,d,ell));caps=list(map(F,caps))
    assert len(caps)==4 and 0<=min(caps)<=max(caps)==d<ell and b>=0 and k>=0
    assert A-b*d>0 and C-k*d>0
    records=[]
    for v in product(*[(d-cap,d) for cap in caps]):
        uu=[]
        for i in range(4):
            z=[v[j] for j in range(4) if j!=i]
            pairs=z[0]*z[1]+z[0]*z[2]+z[1]*z[2]
            U=A-b*v[i]+(C-k*v[i])*sum(z)+(ell-d)*pairs+math.prod(z)
            assert U>0
            uu.append(U)
        margin=16*math.prod(uu)-theta**4
        assert margin>0, ('vertex',list(map(float,v)),float(margin))
        records.append(dict(vertex=v,U=uu,margin=margin))
    return dict(status='PASS',caps=caps,minimum=min(r['margin'] for r in records),vertices=records)


def check_cover(rows,B,theta):
    coverage={}
    for kind in ('low','high'):
        intervals=sorted((F(row['lo']),F(row['hi'])) for row in rows if row['branch']==kind)
        assert intervals or kind=='high'
        if not intervals:continue
        start=F(1,2) if kind=='low' else max(F(1,2),B)
        assert intervals[0][0]==start
        right=start
        for lo,hi in intervals:
            assert start<=lo<hi and lo<=right
            right=max(right,hi)
        assert (1+right)**2>3*theta
        coverage[kind]=dict(start=start,end=right,interval_count=len(intervals))
    if 'high' not in coverage:
        assert B>=coverage['low']['end']
    return coverage


def verify(config,output):
    if not __debug__:raise RuntimeError('Do not run with python -O.')
    raw=Path(config).read_bytes();cfg=json.loads(raw)
    p={k:F(v) for k,v in cfg['global'].items()};theta,e,beta,E,ell,upper,B=[p[k] for k in ['theta','e','beta','E','ell','upper','B']]
    assert 1<theta<2 and 0<e<=E<F(1,2)
    assert coordinate_ratio(beta,3+E,ell)<1 and coordinate_ratio(beta,3+E,upper)<1
    rows=cfg['bins'];assert rows
    assert all(F(row['B'])==B for row in rows)
    coverage=check_cover(rows,B,theta)
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    summaries=[];minimum_dual=None;minimum_vertex=None;total_intervals=0;total_coefficients=0;dual_count=0
    for index,row in enumerate(rows):
        lo,hi,branch=F(row['lo']),F(row['hi']),row['branch']
        d,A,b,C,k=[F(row[x]) for x in ['d','A','b','C','k']]
        certs={};geometries={};keys=['all','special']+(['second'] if branch=='high' else [])
        assert set(row['certs'])==set(keys)
        for key in keys:
            w,g=geometric_weights(theta,e,lo,hi,B,branch,key)
            data=row['certs'][key]
            assert list(map(F,data['w']))==w
            certs[key]=diagonal_certificate(beta,e,F(data['d']),w,data['t'],ell,upper)
            geometries[key]=g
            margin=certs[key]['margin']
            minimum_dual=margin if minimum_dual is None else min(minimum_dual,margin)
            dual_count+=1
        da=certs['all']['d'];ds=min(da,certs['special']['d']);d2=min(da,certs['second']['d']) if branch=='high' else da
        caps=[ds,d2,da,da]
        assert list(map(F,row['caps']))==caps and d==da
        env=certify_envelope(beta,E,e,d,A,b,ell,upper)
        pair=certify_pair(beta,e,d,A,b,C,k)
        assert all(min(map(F,cell['bernstein']['below_sum']))>0 for cell in pair['cells'])
        ep,envelope_independent=audit_envelope(env)
        pp,pair_independent=audit_pair(pair,ep)
        independent=dict(status='PASS',envelope=envelope_independent,pair=pair_independent)
        vertices=vertex_certificate(theta,A,b,C,k,d,caps,ell)
        minimum_vertex=vertices['minimum'] if minimum_vertex is None else min(minimum_vertex,vertices['minimum'])
        env_count=sum(x['leaf_count'] for x in env['pieces']);pair_count=pair['leaf_count']
        coefficient_count=sum(len(v) for x in env['pieces'] for cell in x['cells'] for v in cell['bernstein'].values())+sum(len(v) for cell in pair['cells'] for v in cell['bernstein'].values())
        total_intervals+=env_count+pair_count;total_coefficients+=coefficient_count
        result=dict(status='PASS',index=index,lo=lo,hi=hi,branch=branch,B=B,geometry=geometries,
                    diagonals=certs,envelope=env,pair=pair,independent_polynomial_reconstruction=independent,amplification=vertices)
        path=output/f'profile_{index:03d}.json';path.write_text(json.dumps(string_tree(result),indent=2)+'\n')
        summaries.append(dict(index=index,lo=lo,hi=hi,branch=branch,B=B,d=d,caps=caps,A=A,b=b,C=C,k=k,
                              min_dual=min(c['margin'] for c in certs.values()),min_vertex=vertices['minimum'],
                              envelope_intervals=env_count,pair_intervals=pair_count,coefficient_count=coefficient_count,
                              file=path.name,sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
        print(f'PASS profile {index:02d} {branch:4s} [{float(lo):.4f},{float(hi):.4f}] vertex_margin={float(vertices["minimum"]):.9g}',flush=True)
    summary=dict(status='PASS',scope='Exact analytic two-depth authorization; finite theorem is a separate premise.',
                 parameters=cfg['global'],coverage=coverage,profile_count=len(rows),diagonal_certificate_count=dual_count,
                 amplification_vertex_count=16*len(rows),polynomial_interval_count=total_intervals,
                 polynomial_bernstein_coefficient_count=total_coefficients,minimum_dual_margin=minimum_dual,minimum_vertex_margin=minimum_vertex,
                 coordinate_lower_margin=1-coordinate_ratio(beta,3+E,ell),coordinate_upper_margin=1-coordinate_ratio(beta,3+E,upper),profiles=summaries,
                 parameter_sha256=hashlib.sha256(raw).hexdigest())
    (output/'summary.json').write_text(json.dumps(string_tree(summary),indent=2)+'\n')
    return summary

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--params',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args();summary=verify(args.params,args.output)
    print(json.dumps(string_tree({k:v for k,v in summary.items() if k!='profiles'}),indent=2))

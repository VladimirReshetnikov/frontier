#!/usr/bin/env python3
"""Exact certificate for depth-stratified tilted-contact inequalities.

Only Python's standard library is required. All acceptance comparisons use
fractions.Fraction, and the precomputed rational tangent points are data.
Floating point numbers printed at the end are informational, not proof inputs.
The finite contact alternative is a separate premise.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
import argparse, hashlib, json, math

from certify_sharp_envelope import certify_envelope, certify_pair
from sharp_independent import audit_envelope, audit_pair


def string_tree(obj):
    if isinstance(obj,F): return str(obj)
    if isinstance(obj,dict): return {k:string_tree(v) for k,v in obj.items()}
    if isinstance(obj,(list,tuple)): return [string_tree(v) for v in obj]
    return obj


def rational_dict(d): return {k:F(v) for k,v in d.items()}


def coordinate_ratio(beta,s,t):
    v=(s-t)/2
    return (1+beta*s/3)**3*t*v*v/((1+beta*t)*(1+beta*v)**2)


def h(theta,a): return min(theta,2*theta/(1+a))


def geometric_weights(theta,e,lo,hi,special):
    """Check exact upper and lower contact caps; return endpoint weights.

    Lower-cap formulas have slopes in {0,1}, hence are nondecreasing and
    1-Lipschitz. Ordered reciprocal majorization only requires first upper
    and last lower caps, not feasibility of the relaxed weight vector.
    """
    L=3+e; Gamma=2+e
    assert F(1,2)<=lo<hi and hi<F(3,2)
    if not special:
        M=1+hi
        lower=lambda x:min(F(1,2),max(F(0),x-2*hi-theta))
    else:
        a=min(max(Gamma/2,lo),hi)
        M=min(a,Gamma-a)+min(F(1),theta/(1+a))
        lower=lambda x:min(F(1,2),max(F(0),1+lo-h(theta,lo),x-2*hi-h(theta,hi)))
    m=lower(L); m_start=lower(F(3))
    assert 0<=m_start<=m and m-m_start<=e
    assert M>0 and M<3 and L-M-m>0
    w=[M,L-M-m,m]
    assert sum(w)==L and min(w)>=0
    # At any actual L in [3,L*], both m(L) and L-m(L) increase;
    # these endpoint checks also ensure nonnegative relaxed weights there.
    assert F(3)-M-m_start>0
    return w,dict(M=M,m_at_3=m_start,m_at_Lstar=m,Lstar=L)


def diagonal_certificate(beta,e,d,w,t,ell=F(5,8),upper=F(8,5)):
    beta,e,d=map(F,(beta,e,d));w=list(map(F,w));t=list(map(F,t));L=3+e
    assert beta>0 and 0<=d<e and sum(w)==L and min(w)>=0
    assert len(w)==len(t)==3 and min(t)>0
    assert 0<ell<L/3<upper<L
    assert coordinate_ratio(beta,L,ell)<1
    assert coordinate_ratio(beta,L,upper)<1
    a=[w[j]/t[j]**2 for j in range(3)]
    b=[1/(t[j]*(1+beta*t[j])) for j in range(3)]
    det=a[0]*b[2]-a[2]*b[0]
    assert det>0
    mu=(b[2]-b[0])/det
    nu=(a[0]-a[2])/det
    assert mu>0 and nu>0
    monotonicity=1-mu/ell+nu*beta/(1+beta*L/3)
    assert monotonicity>0
    eps=[1-mu*a[j]-nu*b[j] for j in range(3)]
    eta=sum(eps[j]*((ell if eps[j]>=0 else upper)-t[j]) for j in range(3))
    T=math.prod((1+beta*x)/x for x in t)/(1+beta*(L-d)/3)**3
    C=sum(t)+mu*sum(w[j]/t[j] for j in range(3))+eta-(L-d)-mu*(3-beta*d)
    margin=C+nu*(1-1/T)
    assert T>0 and margin>0, ('dual',float(margin))
    return dict(status='PASS',d=d,weights=w,tangent=t,mu=mu,nu=nu,
                epsilon=eps,eta=eta,T=T,C=C,margin=margin,L_monotonicity_margin=monotonicity,
                coordinate_lower_margin=1-coordinate_ratio(beta,L,ell),
                coordinate_upper_margin=1-coordinate_ratio(beta,L,upper))


def vertex_certificate(theta,A,b,C,k,d,d0,ell):
    theta,A,b,C,k,d,d0,ell=map(F,(theta,A,b,C,k,d,d0,ell))
    assert 0<=d0<=d<ell and b>=0 and k>=0
    assert A-b*d>0 and C-k*d>0
    delta=d-d0
    records=[]
    for v in product((delta,d),(F(0),d),(F(0),d),(F(0),d)):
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
    return dict(status='PASS',minimum=min(r['margin'] for r in records),vertices=records)


def verify(config,output):
    if not __debug__: raise RuntimeError('Do not run with python -O.')
    cfg=json.loads(Path(config).read_text())
    p=rational_dict(cfg['global']);theta,e,beta,E,ell,upper=[p[k] for k in ['theta','e','beta','E','ell','upper']]
    assert 1<theta<2 and 0<e<=E<F(1,2)
    assert p['lower_cap_ceiling']==F(1,2)
    assert p['dual_ell']==ell==F(5,8) and p['dual_upper']==upper==F(8,5)
    assert coordinate_ratio(beta,3+E,ell)<1
    assert coordinate_ratio(beta,3+E,upper)<1
    bins=cfg['bins'];assert bins
    assert F(bins[0]['lo'])==F(1,2)
    assert (1+F(bins[-1]['hi']))**2>3*theta
    for a,b in zip(bins,bins[1:]):assert F(a['hi'])==F(b['lo'])
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    summaries=[];minimum_dual=None;minimum_vertex=None;total_intervals=0;total_coefficients=0
    for index,row in enumerate(bins):
        lo,hi=F(row['lo']),F(row['hi'])
        d,d0,A,b,C,k=[F(row[x]) for x in ['d','d0','A','b','C','k']]
        w_all,g_all=geometric_weights(theta,e,lo,hi,False)
        w_special,g_special=geometric_weights(theta,e,lo,hi,True)
        cert_all=diagonal_certificate(beta,e,d,w_all,row['t_all'])
        cert_special=diagonal_certificate(beta,e,d0,w_special,row['t_special'])
        env=certify_envelope(beta,E,e,d,A,b,ell,upper)
        pair=certify_pair(beta,e,d,A,b,C,k)
        assert all(min(map(F,cell['bernstein']['below_sum']))>0 for cell in pair['cells'])
        # Existing independent reconstruction uses interpolation and exact arithmetic.
        ep,envelope_independent=audit_envelope(env)
        pp,pair_independent=audit_pair(pair,ep)
        independent=dict(status='PASS',envelope=envelope_independent,pair=pair_independent)
        vertices=vertex_certificate(theta,A,b,C,k,d,d0,ell)
        for mar in [cert_all['margin'],cert_special['margin']]:
            minimum_dual=mar if minimum_dual is None else min(minimum_dual,mar)
        minimum_vertex=vertices['minimum'] if minimum_vertex is None else min(minimum_vertex,vertices['minimum'])
        leaves=sum(x['leaf_count'] for x in env['pieces'])+pair['leaf_count']
        coefficient_count=sum(len(v) for x in env['pieces'] for cell in x['cells'] for v in cell['bernstein'].values())+sum(len(v) for cell in pair['cells'] for v in cell['bernstein'].values())
        total_intervals+=leaves;total_coefficients+=coefficient_count
        result=dict(status='PASS',index=index,lo=lo,hi=hi,geometry_all=g_all,geometry_special=g_special,
                    diagonal_all=cert_all,diagonal_special=cert_special,envelope=env,pair=pair,
                    independent_polynomial_reconstruction=independent,amplification=vertices)
        path=output/f'bin_{index:03d}.json'
        path.write_text(json.dumps(string_tree(result),indent=2)+'\n')
        summaries.append(dict(index=index,lo=lo,hi=hi,d=d,d0=d0,A=A,b=b,C=C,k=k,
                              min_dual=min(cert_all['margin'],cert_special['margin']),
                              min_vertex=vertices['minimum'],envelope_intervals=sum(x['leaf_count'] for x in env['pieces']),
                              pair_intervals=pair['leaf_count'],coefficient_count=coefficient_count,
                              file=path.name,sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
        print(f'PASS bin {index:02d} [{float(lo):.4f},{float(hi):.4f}] vertex_margin={float(vertices["minimum"]):.9g}',flush=True)
    summary=dict(status='PASS',scope='Exact analytic depth authorization; finite theorem is a separate premise.',
                 parameters=cfg['global'],bin_count=len(bins),diagonal_certificate_count=2*len(bins),
                 amplification_vertex_count=16*len(bins),polynomial_interval_count=total_intervals,
                 polynomial_bernstein_coefficient_count=total_coefficients,
                 minimum_dual_margin=minimum_dual,minimum_vertex_margin=minimum_vertex,
                 coordinate_lower_margin=1-coordinate_ratio(beta,3+E,ell),
                 coordinate_upper_margin=1-coordinate_ratio(beta,3+E,upper),bins=summaries,
                 parameter_sha256=hashlib.sha256(Path(config).read_bytes()).hexdigest())
    (output/'summary.json').write_text(json.dumps(string_tree(summary),indent=2)+'\n')
    return summary

if __name__=='__main__':
    pa=argparse.ArgumentParser(description=__doc__)
    pa.add_argument('--params',type=Path,default=Path(__file__).with_name('depth_strata_parameters.json'))
    pa.add_argument('--output',type=Path,required=True)
    aa=pa.parse_args();s=verify(aa.params,aa.output)
    print(json.dumps(string_tree({k:v for k,v in s.items() if k!='bins'}),indent=2))

#!/usr/bin/env python3
"""Exact depth certificates with piecewise affine two-coordinate bounds.

Candidate selection is absent from this verifier. Every proof input is rational,
and all sign decisions use fractions.Fraction. The four imported legacy routines
are provided in this package and attributed to the cubic-amplification report.
The new pair cover and finite grid checks are implemented below.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
import argparse, hashlib, json, math
from verify_depth_strata import geometric_weights, diagonal_certificate, coordinate_ratio, string_tree
from certify_sharp_envelope import certify_envelope, certify_polynomials, add, scale, mul, power


def certify_pair_piece(beta,e,d,A,b,C,k,lo,hi):
    q=e-d
    assert 0<=lo<hi<=d and k>=0
    assert min(C-k*lo,C-k*hi)>0 and A-b*d>0
    s=[3+q,F(1)];cc=[C,-k];R=[A,-b]
    N=add(scale(cc,d),R)
    Y=add(mul(s,cc),scale(N,-1))
    first=add(cc,scale(N,beta))
    second=add(scale(cc,2),scale(Y,beta))
    t=add([F(1)],scale(s,beta/3))
    P=add(mul(first,power(second,2)),scale(mul(power(t,3),mul(N,power(Y,2))),-1))
    polys={'positive_c':cc,'positive_row':R,'above_mean':add(scale(N,3),scale(mul(s,cc),-1)),
           'below_sum':Y,'coordinate_barrier':P}
    result=certify_polynomials(polys,lo,hi)
    for cell in result['cells']:
        for key in ['positive_c','positive_row','below_sum']:
            assert min(map(F,cell['bernstein'][key]))>0
    result.update(kind='restricted_affine_pair',status='PASS',lo=lo,hi=hi,
                  params={k:v for k,v in locals().items() if k in ['beta','e','d','A','b','C','k','q']})
    return result


def pair_cover(beta,e,d,A,b,lines):
    assert len(lines)==2
    C0,k0=map(F,[lines[0]['C'],lines[0]['k']])
    C1,k1=map(F,[lines[1]['C'],lines[1]['k']])
    assert 0<=k0<k1 and C0>0 and C1>=C0
    split=(C1-C0)/(k1-k0)
    assert 0<=split<d
    segments=[]
    if split>0:
        segments.append((F(0),split,C1,k1,1))
    segments.append((split,d,C0,k0,0))
    records=[]
    cursor=F(0)
    for lo,hi,C,k,index in segments:
        assert lo==cursor
        for point in [lo,hi]:
            assert C-k*point==max(C0-k0*point,C1-k1*point)
        rec=certify_pair_piece(beta,e,d,A,b,C,k,lo,hi)
        rec['active_line']=index
        records.append(rec)
        cursor=hi
    assert cursor==d
    return dict(status='PASS',lines=lines,split=split,pieces=records)


def grid_certificate(theta,A,b,d,d0,ell,pair):
    assert 0<=d0<=d<ell and b>=0 and A-b*d>0
    lines=[(F(v['C']),F(v['k'])) for v in pair['lines']]
    split=F(pair['split'])
    domains=[]
    for low in [d-d0,F(0),F(0),F(0)]:
        nodes=[low,d]
        if low<split<d:nodes.insert(1,split)
        domains.append(nodes)
    vertices=[]
    for v in product(*domains):
        U=[]
        for i in range(4):
            z=[v[j] for j in range(4) if j!=i]
            c=max(C-k*v[i] for C,k in lines)
            quadratic=z[0]*z[1]+z[0]*z[2]+z[1]*z[2]
            U.append(A-b*v[i]+c*sum(z)+(ell-d)*quadratic+math.prod(z))
        assert min(U)>0
        margin=16*math.prod(U)-theta**4
        assert margin>0,('grid vertex',v,float(margin))
        vertices.append(dict(vertex=v,U=U,margin=margin))
    return dict(status='PASS',axes=domains,grid_vertex_count=len(vertices),
                box_count=math.prod(len(v)-1 for v in domains),
                minimum=min(v['margin'] for v in vertices),vertices=vertices)


def verify(parameters,output):
    if not __debug__:raise RuntimeError('Run without Python -O.')
    cfg=json.loads(Path(parameters).read_text())
    p={k:F(v) for k,v in cfg['global'].items() if isinstance(v,str)}
    theta,e,beta,E,ell,upper=[p[k] for k in ['theta','e','beta','E','ell','upper']]
    assert 1<theta<2 and 0<e<=E<F(1,2) and beta>0
    assert p['lower_cap_ceiling']==F(1,2)
    assert ell==p['dual_ell']==F(5,8) and upper==p['dual_upper']==F(8,5)
    assert coordinate_ratio(beta,3+E,ell)<1 and coordinate_ratio(beta,3+E,upper)<1
    bins=cfg['bins'];assert bins
    assert F(bins[0]['lo'])==F(1,2)
    assert (1+F(bins[-1]['hi']))**2>3*theta
    for a,b in zip(bins,bins[1:]):assert F(a['hi'])==F(b['lo'])
    out=Path(output);out.mkdir(parents=True,exist_ok=True)
    summaries=[];total_envelope=total_pair=total_coeffs=total_vertices=total_boxes=0
    for index,row in enumerate(bins):
        lo,hi=F(row['lo']),F(row['hi'])
        d,d0,A,b=[F(row[k]) for k in ['d','d0','A','b']]
        wall,gall=geometric_weights(theta,e,lo,hi,False)
        wsp,gsp=geometric_weights(theta,e,lo,hi,True)
        dall=diagonal_certificate(beta,e,d,wall,row['t_all'])
        dsp=diagonal_certificate(beta,e,d0,wsp,row['t_special'])
        env=certify_envelope(beta,E,e,d,A,b,ell,upper)
        pair=pair_cover(beta,e,d,A,b,row['pair_lines'])
        grid=grid_certificate(theta,A,b,d,d0,ell,pair)
        envcells=sum(v['leaf_count'] for v in env['pieces'])
        paircells=sum(v['leaf_count'] for v in pair['pieces'])
        coeffs=sum(len(bb) for r in env['pieces']+pair['pieces'] for c in r['cells'] for bb in c['bernstein'].values())
        total_envelope+=envcells;total_pair+=paircells;total_coeffs+=coeffs
        total_vertices+=grid['grid_vertex_count'];total_boxes+=grid['box_count']
        record=dict(status='PASS',index=index,lo=lo,hi=hi,geometry_all=gall,geometry_special=gsp,
                    diagonal_all=dall,diagonal_special=dsp,envelope=env,pair=pair,amplification=grid)
        filename=f'bin_{index:03d}.json';path=out/filename
        path.write_text(json.dumps(string_tree(record),indent=2)+'\n')
        summaries.append(dict(index=index,lo=lo,hi=hi,min_dual=min(dall['margin'],dsp['margin']),
                              min_vertex=grid['minimum'],envelope_intervals=envcells,pair_intervals=paircells,
                              grid_vertices=grid['grid_vertex_count'],boxes=grid['box_count'],
                              coefficient_count=coeffs,file=filename,sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
        print(f'PASS {index:03d} depth=[{lo},{hi}] grid={grid["grid_vertex_count"]} margin={float(grid["minimum"]):.10g}',flush=True)
    result=dict(status='PASS',scope='Exact analytic depth authorization; finite theorem and scalar transfer separate.',
                parameters=cfg['global'],bin_count=len(bins),dual_count=2*len(bins),
                envelope_intervals=total_envelope,pair_intervals=total_pair,
                bernstein_coefficients=total_coeffs,grid_vertices=total_vertices,deficit_boxes=total_boxes,
                minimum_dual_margin=min(v['min_dual'] for v in summaries),
                minimum_vertex_margin=min(v['min_vertex'] for v in summaries),bins=summaries,
                parameter_sha256=hashlib.sha256(Path(parameters).read_bytes()).hexdigest())
    (out/'summary.json').write_text(json.dumps(string_tree(result),indent=2)+'\n')
    return result

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--params',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();result=verify(args.params,args.output)
    print(json.dumps(string_tree({k:v for k,v in result.items() if k!='bins'}),indent=2))

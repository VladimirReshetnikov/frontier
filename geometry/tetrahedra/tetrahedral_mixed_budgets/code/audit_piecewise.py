#!/usr/bin/env python3
"""Independent exact reconstruction of piecewise analytic certificates.

Imports only the independent reconstruction module inherited from the cubic
amplification report, never the primary verifier or its polynomial algebra.
Every polynomial is reconstructed from direct rational formula evaluations.
The parent rectangle, diagonal, two-coordinate, and full grid checks are rebuilt.
"""
from fractions import Fraction as Q
from pathlib import Path
from itertools import product
import argparse,hashlib,json
from verify_strata_independent import (require,rational,normalize_json,multiply,
    barrier_checks,cap_weights,dual_check,audit_cells,envelope_check)


def reconstruct_pair(record,beta,e,d,A,slope,lines):
    require(len(lines)==2,'Exactly two pair lines required')
    coefficients=[(rational(v['C']),rational(v['k'])) for v in lines]
    (c0,k0),(c1,k1)=coefficients
    require(0<=k0<k1 and 0<c0<=c1,'Pair slope/intercept ordering')
    crossing=(c1-c0)/(k1-k0)
    require(0<=crossing<d,'Pair crossing outside expected range')
    require(rational(record['split'])==crossing,'Recorded crossing differs')
    require(record['lines']==lines,'Recorded pair lines differ')
    pieces=[]
    if crossing>0:pieces.append((Q(0),crossing,1))
    pieces.append((crossing,d,0))
    require(len(record['pieces'])==len(pieces),'Wrong active-piece count')
    summaries=[]
    for rec,(lo,hi,active) in zip(record['pieces'],pieces):
        C,k=coefficients[active]
        require((rational(rec['lo']),rational(rec['hi']),rec['active_line'])==(lo,hi,active),'Wrong pair piece')
        for t in [lo,hi]:
            require(C-k*t==max(c-j*t for c,j in coefficients),'Active line does not dominate')
        expected={'beta':beta,'e':e,'d':d,'A':A,'b':slope,'C':C,'k':k,'q':e-d}
        require({a:rational(v) for a,v in rec['params'].items()}==expected,'Pair parameters differ')
        require(A-slope*d>0 and min(C-k*lo,C-k*hi)>0,'Pair positivity premise')
        def formulas(delta):
            s=3+e-d+delta;c=C-k*delta;r=A-slope*delta
            n=d*c+r;y=s*c-n
            return {'positive_c':c,'positive_row':r,'above_mean':3*n-s*c,'below_sum':y,
                    'coordinate_barrier':(c+beta*n)*(2*c+beta*y)**2-(1+beta*s/3)**3*n*y*y}
        degrees={'positive_c':1,'positive_row':1,'above_mean':2,'below_sum':2,'coordinate_barrier':8}
        summary=audit_cells(rec,lo,hi,formulas,degrees,strict=('positive_c','positive_row','below_sum'))
        summaries.append(summary)
    return coefficients,crossing,summaries


def reconstruct_grid(record,theta,d,d0,A,slope,ell,coefficients,crossing):
    require(0<=d0<=d<ell,'Deficit domain')
    require(A-slope*d>0 and slope>=0,'Positive row premise')
    axes=[]
    for minimum in [d-d0,Q(0),Q(0),Q(0)]:
        axis=sorted({minimum,d,*([crossing] if minimum<crossing<d else [])})
        require(len(axis)>=2,'Degenerate deficit axis')
        axes.append(axis)
    require([[rational(t) for t in axis] for axis in record['axes']]==axes,'Wrong deficit subdivision')
    vertices=list(product(*axes))
    require(len(vertices)==record['grid_vertex_count'],'Wrong grid vertex count')
    require(multiply(len(axis)-1 for axis in axes)==record['box_count'],'Wrong box count')
    records={tuple(rational(t) for t in v['vertex']):v for v in record['vertices']}
    require(set(records)==set(vertices) and len(record['vertices'])==len(vertices),'Missing/duplicate grid vertex')
    margins=[]
    for vertex in vertices:
        rows=[]
        for i in range(4):
            other=[vertex[j] for j in range(4) if j!=i]
            c=max(C-k*vertex[i] for C,k in coefficients)
            require(c>0,'Nonpositive pair coefficient at grid vertex')
            pair_sum=sum(other[j]*other[k] for j in range(3) for k in range(j+1,3))
            rows.append(A-slope*vertex[i]+c*sum(other)+(ell-d)*pair_sum+multiply(other))
        require(min(rows)>0,'Positive amplification factors')
        margin=16*multiply(rows)-theta**4
        require(margin>0,'Exact amplification inequality failed')
        require([rational(v) for v in records[vertex]['U']]==rows,'Recorded row formula mismatch')
        require(rational(records[vertex]['margin'])==margin,'Recorded grid margin mismatch')
        margins.append(margin)
    require(rational(record['minimum'])==min(margins),'Recorded minimum grid margin differs')
    return {'vertices':len(vertices),'boxes':record['box_count'],'minimum_margin':min(margins)}


def audit(parameters,certificates):
    raw=parameters.read_bytes();cfg=json.loads(raw)
    p={k:rational(v) for k,v in cfg['global'].items() if isinstance(v,str)}
    theta,e,beta,E,ell,upper=[p[k] for k in ['theta','e','beta','E','ell','upper']]
    require(1<theta<2 and 0<e<=E<Q(1,2) and beta>0,'Global domain')
    require(p['lower_cap_ceiling']==Q(1,2),'Truncation ceiling')
    require(p['dual_ell']==ell==Q(5,8) and p['dual_upper']==upper==Q(8,5),'Coordinate barriers')
    barrier_checks(beta,3+E,ell,upper)
    bins=cfg['bins'];require(bool(bins),'No depth profiles')
    require(rational(bins[0]['lo'])==Q(1,2),'Missing minimum depth')
    require((1+rational(bins[-1]['hi']))**2>3*theta,'Insufficient final depth')
    cursor=Q(1,2);summaries=[];coefficient_count=recorded_count=0
    for index,row in enumerate(bins):
        left,right=rational(row['lo']),rational(row['hi'])
        require(left==cursor and left<right,'Gap/overlap in ordered depth cover')
        require(Q(1,2)<=left<right<Q(3,2),'Depth stratum range')
        cursor=right
        d,d0,A,slope=[rational(row[k]) for k in ['d','d0','A','b']]
        path=certificates/f'bin_{index:03d}.json';record=json.loads(path.read_text())
        require(record['index']==index and rational(record['lo'])==left and rational(record['hi'])==right,'Wrong stratum file')
        dual=[]
        for special,cap,tangentkey,geometrykey,dualkey in [
            (False,d,'t_all','geometry_all','diagonal_all'),
            (True,d0,'t_special','geometry_special','diagonal_special')]:
            weights,geometry=cap_weights(theta,e,left,right,special,Q(1,2))
            require({k:rational(v) for k,v in record[geometrykey].items()}==geometry,'Geometric weights differ')
            tangent=[rational(v) for v in row[tangentkey]]
            checked=dual_check(beta,e,cap,weights,tangent,ell,upper)
            require(rational(record[dualkey]['margin'])==checked['margin'],'Dual margin mismatch')
            require([rational(v) for v in record[dualkey]['weights']]==weights,'Recorded dual weights differ')
            require([rational(v) for v in record[dualkey]['tangent']]==tangent,'Recorded dual tangent differs')
            dual.append(checked)
        env=envelope_check(record['envelope'],beta,E,e,d,A,slope,ell,upper)
        coefficients,crossing,pair=reconstruct_pair(record['pair'],beta,e,d,A,slope,row['pair_lines'])
        grid=reconstruct_grid(record['amplification'],theta,d,d0,A,slope,ell,coefficients,crossing)
        for item in env['pieces']+pair:
            coefficient_count+=item['independent_coefficients'];recorded_count+=item['recorded_coefficients']
        summaries.append({'index':index,'left':left,'right':right,'dual_margins':[v['margin'] for v in dual],
                          'envelope':env,'pair':pair,'grid':grid,'certificate_sha256':hashlib.sha256(path.read_bytes()).hexdigest()})
        print(f'INDEPENDENT PASS {index:03d} grid={grid["vertices"]}',flush=True)
    return {'status':'PASS','scope':'Independent exact analytic reconstruction; no primary checker imported.',
            'parameter_sha256':hashlib.sha256(raw).hexdigest(),'profile_count':len(bins),'dual_count':2*len(bins),
            'grid_vertices':sum(v['grid']['vertices'] for v in summaries),'deficit_boxes':sum(v['grid']['boxes'] for v in summaries),
            'reconstructed_bernstein_coefficients':coefficient_count,'recorded_bernstein_coefficients':recorded_count,
            'minimum_dual_margin':min(m for s in summaries for m in s['dual_margins']),
            'minimum_vertex_margin':min(s['grid']['minimum_margin'] for s in summaries),'profiles':summaries}

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--params',type=Path,required=True)
    parser.add_argument('--certificates',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();result=audit(args.params,args.certificates)
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(normalize_json(result),indent=2)+'\n')
    print(json.dumps(normalize_json({k:v for k,v in result.items() if k!='profiles'}),indent=2))

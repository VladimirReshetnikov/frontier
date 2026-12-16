"""Exact sharp centered-variance and affine pair certificates.
All acceptance checks use Fraction; floating values are only displays.
"""
from fractions import Fraction as F
from math import comb
import json

def trim(a):
    while len(a)>1 and not a[-1]:a.pop()
    return a

def add(*aa):
    c=[F(0)]*max(map(len,aa))
    for a in aa:
        for i,x in enumerate(a):c[i]+=x
    return trim(c)
def scale(a,x):return trim([v*x for v in a])
def mul(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return trim(c)
def power(a,n):
    c=[F(1)]
    for _ in range(n):c=mul(c,a)
    return c

def at(a,x):
    r=F(0)
    for c in a[::-1]:r=r*x+c
    return r

def bernstein(p,lo,hi):
    n=len(p)-1;w=hi-lo
    t=[sum((p[j]*comb(j,i)*lo**(j-i)*w**i for j in range(i,n+1)),F(0)) for i in range(n+1)]
    return [sum((t[j]*F(comb(i,j),comb(n,j)) for j in range(i+1)),F(0)) for i in range(n+1)]

def certify_polynomials(polys,lo,hi,maxdepth=22):
    cells=[]
    def cell(l,h,depth):
        bb={k:bernstein(p,l,h) for k,p in polys.items()}
        if all(min(v)>=0 for v in bb.values()):
            cells.append({'lo':str(l),'hi':str(h),'bernstein':{k:list(map(str,v)) for k,v in bb.items()}})
        else:
            assert depth<maxdepth, ('Unresolved',str(l),str(h),{k:float(min(v)) for k,v in bb.items()})
            mid=(l+h)/2
            cell(l,mid,depth+1);cell(mid,h,depth+1)
    cell(lo,hi,0)
    assert F(cells[0]['lo'])==lo and F(cells[-1]['hi'])==hi
    assert all(a['hi']==b['lo'] for a,b in zip(cells,cells[1:]))
    return {'power':{k:list(map(str,p)) for k,p in polys.items()},'cells':cells,'leaf_count':len(cells)}

def coord_ratio(beta,s,p):
    y=(s-p)/2
    return (1+beta*s/3)**3*p*y*y/((1+beta*p)*(1+beta*y)**2)

def certify_envelope(beta,E,e,d,A,b,ell=F(1,2),u=F(8,5)):
    beta,E,e,d,A,b,ell,u=map(F,[beta,E,e,d,A,b,ell,u])
    q=e-d
    assert beta>0 and b>=0 and 0<e<=E
    assert 0<q<E and 0<d<ell<1 and 1+E/3<u<3+E
    assert coord_ratio(beta,3+E,ell)<1 and coord_ratio(beta,3+E,u)<1
    assert 3*(u-ell)**2<4 # W<1 by Popoviciu
    A_min=(1+beta)*(1+2*beta)/2
    D_max=(1+beta*(1+E/3))**3-beta**3
    assert beta*beta-d*D_max>0 # strict V>0 on the entire domain
    assert 24*A_min*A_min>D_max*D_max # phi'(W)>0 on [0,1]
    s=[F(3),F(1)];m=scale(s,F(1,3))
    t=add([F(1)],scale(m,beta));t3=power(t,3)
    D=add(t3,[-beta**3]);V=add([beta*beta],scale(D,-d))
    aa=scale(add(mul(t3,m),scale(t,-beta*beta)),F(1,2))
    BB=mul(t3,add(power(m,3),[-F(1)]))
    Q0=scale(power(s,2),F(1,3))
    pieces=[]
    for lo,hi,H in [(F(0),q,[A]),(q,E,[A+b*q,-b])]:
        inside=add(scale(Q0,-d),scale(s,d*d),[-d**3],scale(H,-1))
        U=scale(add([F(1)],scale(s,beta),scale(Q0,beta*beta),mul(D,inside)),F(2))
        Z=add(mul(aa,U),scale(mul(BB,V),-1))
        P=add(scale(mul(V,power(Z,2)),54),scale(mul(power(D,2),power(U,3)),-1))
        polys={'V':V,'U':U,'V_minus_U':add(V,scale(U,-1)),'Z':Z,'squared_margin':P}
        pieces.append(certify_polynomials(polys,lo,hi))
    return {'kind':'sharp_envelope','params':{k:str(v) for k,v in locals().items() if k in ['beta','E','e','d','A','b','ell','u','q']},'global_variance_upper':str(F(3,4)*(u-ell)**2),'monotonicity_margin':str(24*A_min*A_min-D_max*D_max),'pieces':pieces,'status':'PASS'}

def certify_pair(beta,e,d,A,b,C,k):
    beta,e,d,A,b,C,k=map(F,[beta,e,d,A,b,C,k]);q=e-d
    assert beta>0 and b>=0 and k>=0
    assert 0<d<e and C-k*d>0 and A-b*d>0
    s=[3+q,F(1)];cc=[C,-k];R=[A,-b]
    N=add(scale(cc,d),R)
    Y=add(mul(s,cc),scale(N,-1))
    one=add(cc,scale(N,beta))
    two=add(scale(cc,2),scale(Y,beta))
    t=add([F(1)],scale(s,beta/3))
    P=add(mul(one,power(two,2)),scale(mul(power(t,3),mul(N,power(Y,2))),-1))
    polys={'positive_c':cc,'positive_row':R,'above_mean':add(scale(N,3),scale(mul(s,cc),-1)),'below_sum':Y,'coordinate_barrier':P}
    result=certify_polynomials(polys,F(0),d)
    result.update({'kind':'affine_pair','params':{k:str(v) for k,v in locals().items() if k in ['beta','e','d','A','b','C','k','q']},'status':'PASS'})
    return result

def certify_vertices(theta,A,b,C,k,d,d0):
    from itertools import product
    theta,A,b,C,k,d,d0=map(F,[theta,A,b,C,k,d,d0])
    assert theta>0 and b>=0 and k>=0
    assert 0<=d0<d and C-k*d>0 and A-b*d>0
    delta=d-d0;vertices=[]
    for v in product(*[(delta,d),(F(0),d),(F(0),d),(F(0),d)]):
        uu=[A-b*v[i]+(C-k*v[i])*(sum(v)-v[i]) for i in range(4)]
        p=F(1)
        for x in uu:
            assert x>0;p*=x
        margin=16*p-theta**4
        assert margin>0,(v,margin,float(margin))
        vertices.append({'vertex':list(map(str,v)),'U':list(map(str,uu)),'margin':str(margin)})
    return {'kind':'vertex_amplification','params':{k:str(v) for k,v in locals().items() if k in ['theta','A','b','C','k','d','d0','delta']},'vertices':vertices,'status':'PASS'}

if __name__=='__main__':
    import argparse
    pa=argparse.ArgumentParser();pa.add_argument('params');pa.add_argument('--output');aa=pa.parse_args()
    with open(aa.params) as f:p=json.load(f)
    E=certify_envelope(*[p[k] for k in ['beta','E','e','d','A','b']])
    out={'envelope':E}
    if 'C' in p:
        out['pair']=certify_pair(*[p[k] for k in ['beta','e','d','A','b','C','k']])
        out['vertices']=certify_vertices(*[p[k] for k in ['theta','A','b','C','k','d','d0']])
    if aa.output:
        with open(aa.output,'w') as f:json.dump(out,f,indent=2)
    print(json.dumps({'status':'PASS','envelope_cells':[x['leaf_count'] for x in E['pieces']],'pair_cells':out.get('pair',{}).get('leaf_count'),'vertices':len(out.get('vertices',{}).get('vertices',[]))}))

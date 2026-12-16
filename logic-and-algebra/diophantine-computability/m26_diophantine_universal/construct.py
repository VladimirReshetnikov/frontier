#!/usr/bin/env python3
"""Generate a literal quartic (sum of quadratic residuals), over N.
Q(t,w)=0 iff M26 beeps at pre-transition time t, after projection.
P(n,t,w,s)=Q(t,w)+(t-n-s)^2.  Requires sympy only for sparse output.
No computation of large Diophantine witnesses is needed to generate syntax.
"""
import json, hashlib
from pathlib import Path
import sympy as S
HERE=Path(__file__).resolve().parent

def table():
    raw=(HERE/'machine.tm').read_bytes()
    # Git's blob hash binds the exact upstream bytes.
    assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='0da4ce4b56b7a861495dcdd82f88b984dc41ed26'
    lines=raw.decode().splitlines(); assert lines[0]=='entry=0'
    T={}
    for i,line in enumerate(lines[1:]):
        q,*arms=line.split(); assert int(q)==i and len(arms)==2
        for b,a in enumerate(arms):
            assert a[0] in '01' and a[1] in 'LR'
            T[i,b]=(int(a[0]),a[1],int(a[2:]))
    assert len(T)==52 and T[11,0]==(1,'L',2)
    assert all(0<=p<26 for _,_,p in T.values())
    return T

class Builder:
    def __init__(self):
        self.vars=[]; self.rs=[]; self.names=set(); self.power_calls=0
    def var(self,name):
        assert name not in self.names, name
        self.names.add(name); v=S.Symbol(name); self.vars.append(v); return v
    def fresh(self,label):
        return self.var(f'v{len(self.vars):04d}_{label}')
    def eq(self,a,b=0,label=''):
        r=S.expand(a-b)
        if r==0: return
        assert not (r.free_symbols-set(self.vars))
        assert S.Poly(r,*sorted(r.free_symbols,key=str)).total_degree()<=2 if r.free_symbols else True
        self.rs.append((label,r))
    def le(self,a,b,label='le'):
        self.eq(a+self.fresh('slack'),b,label)
    def lt(self,a,b,label='lt'):
        self.le(a+1,b,label)
    def mul(self,a,b,label='mul'):
        v=self.fresh(label); self.eq(v,a*b,label); return v
    def congr(self,a,b,m,label='cong'):
        u,v=self.fresh('qplus'),self.fresh('qminus')
        self.eq(a+m*u,b+m*v,label)
    def norm(self,a,x,y):
        d=self.fresh('normD'); self.eq(d,a*a-1,'norm radicand')
        y2=self.mul(y,y,'normY2')
        self.eq(x*x,1+d*y2,'Pell norm')
    def pell_positive(self,a,k,x,y):
        # Criterion from PellRepresentation.finiteCriterion / ModelRepPell.
        # k>=1, hence the zero-index branch is not needed.
        u,w,s,h,b=[self.fresh('pell_'+i) for i in ('u','w','s','h','b')]
        self.lt(1,a,'Pell base'); self.le(k,y,'Pell index bound')
        self.norm(a,x,y); self.norm(a,u,w); self.norm(b,s,h)
        self.lt(1,b,'auxiliary Pell base')
        self.congr(b,1,4*y,'Pell b=1 mod 4y')
        self.congr(b,a,u,'Pell b=a mod u')
        self.lt(0,w,'positive Pell ordinate')
        y2=self.mul(y,y,'divY2'); self.eq(w,y2*self.fresh('divquot'),'y^2 divides w')
        self.congr(s,x,u,'Pell s=x mod u'); self.congr(h,k,4*y,'Pell h=k mod 4y')
    def power(self,b,e,m):
        # m=b^e for b>=1 and e>=0; use positive exponent k=e+1.
        self.power_calls+=1
        self.lt(0,b,'positive power base'); k=e+1; W=b+k
        M=self.mul(m,b,'positive_power_output')
        a,T,z,x,y=[self.fresh('pow_'+i) for i in ('a','T','z','x','y')]
        self.pell_positive(a,k,x,y)
        self.le(b,a,'a>=base')
        self.congr(x,y*(a-b)+M,T,'power congruence')
        self.eq(2*a*b,T+b*b+1,'power modulus')
        self.lt(M,T,'power upper bound')
        wz=self.mul(W,z,'wz'); self.norm(W+1,a,wz)
    def subset_context(self,v):
        B=self.fresh('subset_radix'); E=self.fresh('subset_binomial')
        self.power(2,v+1,B); self.power(B+1,v,E)
        return B,E
    def subset(self,u,ctx):
        B,E=ctx; F=self.fresh('subset_shift'); self.power(B,u,F)
        q,r=self.fresh('odd_quotient'),self.fresh('remainder')
        self.eq(E,F*(2*q+1)+r,'odd binomial coefficient'); self.lt(r,F,'remainder bound')
    def sparse(self):
        idx={v:i for i,v in enumerate(self.vars)}
        out=[]
        for label,r in self.rs:
            vs=sorted(r.free_symbols,key=lambda x:idx[x]); terms=[]
            if not vs: terms=[[int(r),[]]]
            else:
                for powers,c in S.Poly(r,*vs).terms():
                    mon=[idx[v] for v,p in zip(vs,powers) for _ in range(p)]
                    terms.append([int(c),mon])
            out.append({'label':label,'terms':terms})
        return out

def build():
    tab=table(); b=Builder(); t=b.var('t')
    L,D,R,Z,G,I,J=[b.var(k) for k in ('L','D','R','Z','G','I','J')]
    W=2*t+3
    b.power(2,W,L); b.eq(L,2*D,'half radix')
    exponent=b.mul(W,t,'row_exponent'); b.power(2,exponent,R)
    b.eq(Z,L*R,'full radix'); b.eq((L-1)*G,Z-1,'geometric mask')
    b.eq(I,(D-2)*G,'interior mask'); b.power(2,t+1,J)
    T,Tlo,Thi,C=[b.var(k) for k in ('T','Tlo','Thi','C')]
    b.eq(T,Tlo+R*Thi,'split tape'); b.lt(Tlo,R,'low tape range')
    b.eq(T+C,I,'complement in interior')
    b.subset(T,b.subset_context(I))
    ctx=[b.subset_context(C),b.subset_context(T)]
    A={}; lo={}; hi={}
    for q,s in tab:
        A[q,s],lo[q,s],hi[q,s]=[b.var(f'{p}_{q:02d}_{s}') for p in ('A','lo','hi')]
        b.eq(A[q,s],lo[q,s]+R*hi[q,s],'split arm')
        b.lt(lo[q,s],R,'low arm range')
        b.subset(A[q,s],ctx[s])
    for q in range(26):
        left=sum(lo[a] for a,(_,d,p) in tab.items() if d=='L' and p==q)
        right=sum(lo[a] for a,(_,d,p) in tab.items() if d=='R' and p==q)
        b.eq(A[q,0]+A[q,1],(J if q==0 else 0)+D*left+2*L*right,'state flow '+str(q))
    erase=sum(lo[a] for a,(w,_,_) in tab.items() if a[1]==1 and w==0)
    write=sum(lo[a] for a,(w,_,_) in tab.items() if a[1]==0 and w==1)
    b.eq(T+L*erase,L*(Tlo+write),'tape flow')
    b.lt(0,hi[11,0],'marked arm in final row')
    return b

def main():
    b=build(); qv=len(b.vars); qr=len(b.rs); n=b.var('n'); s=b.var('cutoff_slack')
    b.eq(b.vars[0],n+s,'cutoff')
    records=b.sparse()
    d={'format':'Each residual is a sum of coefficient * product(variables[i] for i in monomial). Polynomial is sum of residual squares. All variables natural.',
       'variables':list(map(str,b.vars)), 'Q':{'parameter_indices':[0],'variable_count':qv,'residual_count':qr},
       'P':{'parameter_indices':[qv],'variable_count':len(b.vars),'residual_count':len(records)},
       'power_calls':b.power_calls,'max_residual_degree':max(len(m) for r in records for c,m in r['terms']),
       'residuals':records}
    (HERE/'polynomial.json').write_text(json.dumps(d,indent=1)+'\n')
    # Literal sparse quartic, not just a circuit. Each residual square is expanded.
    from collections import defaultdict
    acc=defaultdict(int)
    for r in records:
        for c,m in r['terms']:
            for c2,m2 in r['terms']:
                acc[tuple(sorted(m+m2))]+=c*c2
    out=[[c,list(m)] for m,c in sorted(acc.items()) if c]
    d2={'format':'P is the sum of coefficient * product(variables[i] for i in monomial). Q omits the final cutoff square.', 'variables':d['variables'],'terms':out}
    (HERE/'expanded_P.json').write_text(json.dumps(d2,separators=(',',':'))+'\n')
    print(f'Q: {qv} coordinates including t; {qr} quadratic residuals')
    print(f'P: {len(b.vars)} coordinates including n; {len(records)} quadratic residuals; {len(out)} expanded monomials')
    print(f'Power calls: {b.power_calls}; exact degree: {max(len(m) for c,m in out)}')

if __name__=='__main__': main()

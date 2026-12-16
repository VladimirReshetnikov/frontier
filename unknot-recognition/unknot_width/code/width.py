"""A bounded exact recognizer. INCONCLUSIVE never means KNOTTED.
Python 3.10+, with no third-party packages. Integer labels start at 0.
"""
from itertools import combinations
from math import gcd
from argparse import ArgumentParser
from pathlib import Path
import json
from vendor.diagram import Diagram


def over_arcs(diagram):
    """At gate i the two underarcs are i and i+1 (indices modulo n)."""
    if not diagram.crossings:
        return []
    gates, tops = [], {}
    for dart in diagram.traversal():
        if dart % 2:
            tops[dart // 4] = len(gates) - 1
        else:
            gates.append(dart // 4)
    return [tops[g] % len(gates) for g in gates[1:] + gates[:1]]


def determinant(a):
    """Bareiss determinant, including the empty determinant."""
    a = [list(row) for row in a]
    sign = div = 1
    for k in range(len(a)-1):
        j = next((j for j in range(k,len(a)) if a[j][k]),None)
        if j is None:
            return 0
        if j != k:
            sign = -sign
            a[k], a[j] = a[j], a[k]
        pivot = a[k][k]
        for i in range(k+1,len(a)):
            for j in range(k+1,len(a)):
                t = pivot*a[i][j] - a[i][k]*a[k][j]
                a[i][j],rem = divmod(t,div)
                if rem:
                    raise ArithmeticError("inexact Bareiss division")
            a[i][k] = 0
        div = pivot
    return sign*a[-1][-1] if a else 1


def fox(over):
    """Set x0=0. A parity argument guarantees full column rank."""
    n=len(over)
    rows=[]
    for i,o in enumerate(over):
        a=[0]*n
        a[i]+=1
        a[(i+1)%n]+=1
        a[o]-=2
        rows.append(a[1:])
    # First n-1 rows are independent modulo 2, determinant odd.
    m=abs(determinant(rows[:-1]))
    for i in range(n-1):
        if m==1:
            break
        m=gcd(m,determinant(rows[:i]+rows[i+1:]))
    return m


class Table:
    """Product table on words of length at most w. Includes empty factors.
    Relations have the form a*b=c, with signed reversal unnecessary in G2.
    """
    def __init__(self,over,w,limit=2_000_000):
        if w<2:
            raise ValueError("use width at least two")
        n=len(over)
        self.over=over
        self.width=w
        self.words=[()]
        self.num={():0}
        layer=[()]
        for step in range(w):
            more=[]
            for u in layer:
                for i in range(n):
                    if u and u[-1]==i:
                        continue
                    v=u+(i,)
                    if len(self.words)>=limit:
                        raise OverflowError("word budget reached")
                    self.num[v]=len(self.words)
                    self.words.append(v)
                    more.append(v)
            layer=more
        self.inv=[self.num[u[::-1]] for u in self.words]
        self.p=list(range(len(self.words)))
        self.arcs=list(range(1,n+1))
        for i,o in enumerate(over):
            j=(i+1)%n
            self.join(self.idx((i,o)),self.idx((o,j)))
        # All concatenations with total pre-reduction length at most w.
        # The list is ordered by length. Include all six triangle orientations.
        triples=[]
        for a,u in enumerate(self.words):
            for b,v in enumerate(self.words):
                if len(u)+len(v)>w:
                    break
                triples.append((a,b,self.idx(u+v)))
        self.triples=triples
        self.saturate()

    def idx(self,u):
        t=[]
        for i in u:
            if t and t[-1]==i:
                t.pop()
            else:
                t.append(i)
        return self.num[tuple(t)]

    def find(self,a):
        while self.p[a]!=a:
            self.p[a]=self.p[self.p[a]]
            a=self.p[a]
        return a

    def join(self,a,b):
        x,y=self.find(a),self.find(b)
        if x==y:
            return False
        self.p[max(x,y)]=min(x,y)
        return True

    def saturate(self):
        self.rounds=0
        while True:
            self.rounds+=1
            change=False
            f=self.find
            for i,j in enumerate(self.inv):
                change |= self.join(j,self.inv[f(i)])
            mul={}
            for a,b,c in self.triples:
                A,B,C=self.inv[a],self.inv[b],self.inv[c]
                for x,y,z in ((a,b,c),(A,c,b),(c,B,a),(B,A,C),(C,a,B),(b,C,A)):
                    key=f(x),f(y)
                    change |= self.join(z,mul.setdefault(key,f(z)))
            if not change:
                break
        self.mul=mul
        self.reps=sorted(set(map(self.find,self.arcs)))
        self.moves=[(x,y,z) for (x,y),z in mul.items()]
        self.rev={f(i):f(j) for i,j in enumerate(self.inv)}

    def finite_witness(self):
        """Check a complete right action on the named classes."""
        members=sorted(self.rev)
        steps={}
        for a in members:
            for x in self.reps:
                if (a,x) not in self.mul:
                    return None
                steps[a,x]=self.mul[a,x]
        for a in members:
            for x in self.reps:
                if steps[steps[a,x],x]!=a:
                    return None
            for i,o in enumerate(self.over):
                x,y,t=map(self.find,(1+i,1+(i+1)%len(self.over),1+o))
                if steps[steps[a,x],t]!=steps[steps[a,t],y]:
                    return None
        return len(members)

    def costs(self,seeds,cap=None):
        """Minimum number of seed leaves for each class, with optional cap."""
        d={0:0}
        proof={0:()}
        for s in seeds:
            if s!=0:
                d[s]=1
                proof[s]=(s,)
        def improve(z,val,step):
            if (cap is None or val<=cap) and (z not in d or val<d[z]):
                d[z]=val
                proof[z]=step
                return True
            return False
        # At most |classes| rounds suffice by a minimum-height tree argument.
        for _ in range(len(self.rev)+1):
            changed=False
            for x,y in self.rev.items():
                if x in d:
                    changed |= improve(y,d[x],('inv',x))
            for x,y,z in self.moves:
                if x in d and y in d:
                    changed |= improve(z,d[x]+d[y],('mul',x,y))
            if not changed:
                break
        else:
            raise RuntimeError('iteration bound exceeded')
        if not all(x in d for x in self.reps):
            return None
        return max(d[x] for x in self.reps),proof

    def best(self,k,cap=None):
        best=None
        k=min(k,len(self.reps))
        for s in combinations(self.reps,k):
            obj=self.costs(s,cap)
            if obj is not None and (best is None or obj[0]<best[0]):
                best=(obj[0],s,obj[1])
                if best[0]==1:
                    break
        return best

    def formula(self,plan):
        """QF_NRA formula. SAT is knotted, UNSAT is unknotted.
        Each class denotes a rotation. The picked letters are half turns.
        """
        _,seeds,pr=plan
        out=['(set-logic QF_NRA)']
        def entry(s,i,j):
            return f'm{s}_{i}{j}'
        def coord(s,i):
            return f'x{s}_{i}'
        done=set()
        def emit(s):
            if s in done:
                return
            step=pr[s]
            if s in seeds:
                for i in range(3):
                    out.append(f'(declare-const {coord(s,i)} Real)')
                out.append('(assert (= (+ '+' '.join(f'(* {coord(s,i)} {coord(s,i)})' for i in range(3))+') 1.0))')
            elif s:
                for a in step[1:]:
                    emit(a)
            for i in range(3):
                for j in range(3):
                    v='1.0' if i==j else '0.0'
                    if s in seeds:
                        v=f'(- (* 2.0 {coord(s,i)} {coord(s,j)}) {v})'
                    elif s and step[0]=='inv':
                        v=entry(step[1],j,i)
                    elif s:
                        v=prod(step[1],step[2],i,j)
                    out.append(f'(define-fun {entry(s,i,j)} () Real {v})')
            done.add(s)
        def prod(a,b,i,j):
            return '(+ '+' '.join(f'(* {entry(a,i,l)} {entry(b,l,j)})' for l in range(3))+')'
        letters=list(map(self.find,self.arcs))
        for s in letters:
            emit(s)
        for i,o in enumerate(self.over):
            a,b,h=letters[i],letters[(i+1)%len(letters)],letters[o]
            for r in range(3):
                for t in range(3):
                    v='1.0' if r==t else '0.0'
                    out.append(f'(assert (= {prod(a,a,r,t)} {v}))')
                    out.append(f'(assert (= {prod(a,h,r,t)} {prod(h,b,r,t)}))')
        neq=[f'(distinct {entry(a,r,t)} {entry(letters[0],r,t)})' for a in letters[1:] for r in range(3) for t in range(3)]
        out.append('(assert (or '+' '.join(neq)+'))' if neq else '(assert false)')
        out.append('(check-sat)')
        return '\n'.join(out)+'\n'


def solve(dgm,w=2,k=2,limit=2_000_000,formula=None):
    over=over_arcs(dgm)
    ans=dict(c=len(over),b=len(set(over)),fox=fox(over),w=w,verdict='INCONCLUSIVE')
    if not over:
        return dict(ans,verdict='UNKNOT',reason='circle')
    if ans['fox']>1 and formula is None:
        return dict(ans,verdict='KNOTTED',reason='Fox')
    try:
        tab=Table(over,w,limit)
    except OverflowError:
        return dict(ans,reason='word budget')
    ans.update(words=len(tab.words),rounds=tab.rounds,letters=len(tab.reps))
    if len(tab.reps)==1:
        ans.update(verdict='UNKNOT',reason='equal letters')
    elif ans['fox']>1:
        ans.update(verdict='KNOTTED',reason='Fox')
    elif tab.finite_witness() is not None:
        ans.update(verdict='KNOTTED',reason='permutation action')
    if ans['verdict']!='INCONCLUSIVE' and formula is None:
        return ans
    for j in range(1,k+1):
        plan=tab.best(j)
        if plan:
            cost,seeds,_=plan
            ans.update(seeds=[i-1 for i in seeds],leaves=cost)
            if j<=2 and ans['fox']==1:
                ans.update(verdict='UNKNOT',reason='dihedral')
            if formula is not None:
                Path(formula).write_text(tab.formula(plan))
                ans['formula']=str(formula)
            break
    return ans


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('-w','--width',default=2,type=int)
    parser.add_argument('-k','--seeds',default=2,type=int)
    parser.add_argument('--limit',default=2_000_000,type=int)
    parser.add_argument('--formula',help='write an SMT file when seeds are found')
    args=parser.parse_args()
    print(json.dumps(solve(Diagram.from_json(json.loads(args.input.read_text())),
           args.width,args.seeds,args.limit,args.formula),indent=2))

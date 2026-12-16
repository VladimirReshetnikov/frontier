"""Small SAT adapter for the exact sampler, with no external dependencies.

Use 1-based signed literals. A projected point x is an integer, with bit i
assigned to the variable visible[i]. Provide a different solver in place of
solve() for larger examples. This demonstrator compiles dense parity rows.
"""
from itertools import product
from random import Random
from sampler import Sampler, Cell

def solve(clauses):
    """Very small, deterministic DPLL. Output a partial satisfying assignment
    or None. Any omitted variable can be set to false."""
    def search(f, env):
        while f:
            if any(len(c)==0 for c in f):
                return None
            a = next((c[0] for c in f if len(c)==1),None)
            if a is None:
                z = min(f,key=len)[0]
                for sign in (z,-z):
                    ans = search(f+[(sign,)],env.copy())
                    if ans is not None:
                        return ans
                return None
            env[abs(a)] = a>0
            f = [tuple(x for x in c if x!=-a) for c in f if a not in c]
        return env
    return search(list(clauses),{})

def restrict(nvars, visible, cell):
    """Tseitin-encode the cell membership predicate with width at most 3."""
    out = []
    top = nvars
    def gate(a,b,op):
        nonlocal top
        top += 1
        z = top
        for i,j in product((0,1),repeat=2):
            # If a=i and b=j then z=op(i,j). a,b may themselves be literals.
            out.append((-a if i else a, -b if j else b, z if op(i,j) else -z))
        return z
    def fold(xs,op):
        y = xs[0]
        for x in xs[1:]:
            y = gate(y,x,op)
        return y
    if cell.skip is not None:
        diff = [-v if (cell.skip>>i)&1 else v for i,v in enumerate(visible)]
        out.append((fold(diff,lambda a,b:a|b),))
    for i,v in enumerate(visible):
        if (cell.fixed>>i)&1:
            out.append((v if (cell.bits>>i)&1 else -v,))
    for j,row in enumerate(cell.rows):
        terms = [v for i,v in enumerate(visible) if row>>i&1]
        rhs = cell.target>>j & 1
        if terms:
            z = fold(terms,lambda a,b:a^b)
            out.append((z if rhs else -z,))
        elif rhs:
            out.append(())  # 0 = 1
    return top,out

class ProjectedCNF:
    def __init__(self,nvars,clauses,visible,*,decision=False,solver=solve):
        self.nvars = nvars
        self.clauses = [tuple(c) for c in clauses]
        self.visible = tuple(visible)
        self.decision = decision
        self.solver = solver
        self.calls = 0
        assert self.visible and len(set(self.visible))==len(self.visible)
        assert all(1<=v<=nvars for v in self.visible)
        assert all(1<=abs(a)<=nvars for c in self.clauses for a in c)

    def ask(self,cell):
        self.calls += 1
        _,extra = restrict(self.nvars,self.visible,cell)
        env = self.solver(self.clauses+extra)
        if self.decision:
            return env is not None
        if env is None:
            return None
        x = sum(int(env.get(v,False))<<i for i,v in enumerate(self.visible))
        assert cell.contains(x)
        return x

def example():
    # Three visible bits x1,x2,x3. Only x=0,1,2,3,4 have completions.
    # Hidden variable 4+i is free iff x>i, for i=0,1,2,3.
    clauses = [(-3,-2),(-3,-1)]
    for i in range(4):
        for value in range(i+1):
            diff = tuple(-j if (value>>(j-1))&1 else j for j in (1,2,3))
            clauses.append(diff+(-(4+i),))
    return ProjectedCNF(7,clauses,[1,2,3])

def verify():
    o = example()
    def satisfies(word):
        return all(any(bool(word>>(abs(lit)-1)&1)==(lit>0) for lit in c)
                   for c in o.clauses)
    counts = [sum(satisfies(x+(y<<3)) for y in range(16)) for x in range(8)]
    assert counts==[1,2,4,8,16,0,0,0]
    for row in range(8):
        for b in (0,1):
            for skip in [None]+list(range(8)):
                for bits in range(4):
                    q = Cell((row,),b,skip,3,bits)
                    candidates = [x for x in range(8) if counts[x] and q.contains(x)]
                    x = o.ask(q)
                    assert x in candidates if candidates else x is None
    print("Completions by visible point:",counts)
    print("Projected CNF checks:",o.calls,"restrictions against direct enumeration")
    o.calls = 0
    draws = Sampler(3,o.ask,rng=Random(73818)).sample(6)
    assert len(draws)==6 and all(counts[x] for x in draws)
    print("One reproducible batch:",draws,"oracle calls:",o.calls)
    print("All CNF checks passed.")

if __name__=='__main__':
    verify()


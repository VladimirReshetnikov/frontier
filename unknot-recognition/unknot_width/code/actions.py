"""Finite field witnesses. Each final list is verified from the original crossings."""
from itertools import product
from width import over_arcs

def mul(x,y,p):
    a,b,c,d=x
    e,f,g,h=y
    z=((a*e+b*g)%p,(a*f+b*h)%p,(c*e+d*g)%p,(c*f+d*h)%p)
    return min(z,tuple((-i)%p for i in z))


def eye():
    return (1,0,0,1)


def verify(diagram,record):
    over=over_arcs(diagram)
    p=record['p']
    if type(p)!=int or p<3 or any(p%i==0 for i in range(2,p)):
        return False
    a=[tuple(x) for x in record['matrices']]
    if len(a)!=len(over):
        return False
    for x in a:
        if len(x)!=4 or any(type(y)!=int or not 0<=y<p for y in x):
            return False
        if (x[0]*x[3]-x[1]*x[2])%p!=1 or mul(x,eye(),p)!=x or mul(x,x,p)!=eye():
            return False
    if len(set(a))<2:
        return False
    return all(mul(a[i],a[o],p)==mul(a[o],a[(i+1)%len(a)],p) for i,o in enumerate(over))


def trial(diagram,table,plan,primes=(3,5,7,11,13,17,19)):
    """Try one first seed by conjugacy heuristic. Failure is silent."""
    _,seeds,proof=plan
    reps=list(map(table.find,table.arcs))
    over=over_arcs(diagram)
    order=[]
    def visit(a):
        if a==0 or a in seeds or a in order:
            return
        for x in proof[a][1:]:
            visit(x)
        order.append(a)
    for i in reps:
        visit(i)
    for p in primes:
        hits=set()
        for a,b,c in product(range(p),repeat=3):
            z=(a,b,c,(-a)%p)
            if (-a*a-b*c)%p==1:
                hits.add(mul(z,eye(),p))
        hits=sorted(hits)
        for sub in product(hits,repeat=len(seeds)-1):
            vals={0:eye(),**dict(zip(seeds,(hits[0],)+sub))}
            for a in order:
                step=proof[a]
                if step[0]=='inv':
                    x,y,z,t=vals[step[1]]
                    vals[a]=mul((t,-y,-z,x),eye(),p)
                else:
                    vals[a]=mul(vals[step[1]],vals[step[2]],p)
            u=[vals[i] for i in reps]
            if len(set(u))>1 and all(mul(u[i],u[o],p)==mul(u[o],u[(i+1)%len(u)],p) for i,o in enumerate(over)):
                wit={'p':p,'matrices':u}
                if verify(diagram,wit):
                    return wit
    return None

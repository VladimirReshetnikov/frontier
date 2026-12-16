"""Rational certificate for the symmetric bound.  Python 3, standard library."""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from collections import Counter
assert __debug__

X=F(123,100)
x0=F(112,100)
goal=2*X
tlist=[F(j,40) for j in range(20,49)]
@lru_cache(None)
def c(t):
    assert 0<=t<2
    v=2-t
    b=10**9
    n=int(b*float(v)**(1/3))
    while n**3*v.denominator>b**3*v.numerator:
        n-=1
    assert 0<=n and n**3*v.denominator<=b**3*v.numerator
    return 3*F(n,b)-3+t/2
@lru_cache(None)
def lower(l,h):
    """Return a pair of coefficients a,b for the minorant a+b*D."""
    m=(l+h)/2
    # T=u, with a secant for c and a secant for the concave quadratic
    def free(d):
        return X*X/6+d*d/2+c(X+d)+(2-X-d)*d
    cand=[]
    if X+h<2:
        b=(free(h)-free(l))/(h-l)
        cand.append((free(l)-b*l,b))
    # T fixed. Use the tangent to the resulting convex quadratic.
    for t in tlist:
        if t>X+l: break
        f=X*X/6+m*m/2+(X+m)/t*(t+c(t)-X+(1-t)*m)
        b=m+(t+c(t)-X+(1-t)*(X+2*m))/t
        cand.append((f-m*b,b))
    return max(cand,key=lambda z:z[0]+z[1]*m)
@lru_cache(None)
def boost(d,B):
    D=-d
    return min(x*x/6+D*D/2+(x+D)-B*(x-c((x+D)/B)+((x+D)/B-1)*D)+(x-X)*D for x in (x0,X))
@lru_cache(None)
def high(d,D,B):
    def at(x):
        w=x/3+(D-d)/2
        p=x+D-w
        v=x*x/6+D*D/2+F(1,2)-p*(p-1)/2+(2-p)*D-w*(1-B+w)+(x-X)*D
        slope=p-F(1,2)+D-1+B-2*w
        return v-slope*slope/6
    return min(at(X), at(x0))
@lru_cache(None)
def partial(d,D,B,top):
    # discard only edge to D=a, use secant of r for u,u/B, convex -> cost w/u loss
    return min(x*x/6+d*d/2+(x-d)-B*(x-c((x-d)/B)-((x-d)/B-1)*d)-(x-X)*d
       -gamma*(x/3+(D-d)/2)-gamma*gamma/12
       for x in (X,x0) for gamma in [(1-B)*(1-(F(1,2)+F(2,3)*((x-top)*(1+1/B)/2-1)-top))])
Bs=[F(j,100) for j in range(82,100)]
counts=Counter()
def visit(box,depth=0):
    lo,hi=zip(*box)
    if lo[1]>hi[2] or lo[1]+2*lo[2]>hi[0] or hi[1]<-hi[0]:
        counts['order']+=1
        return
    d,a,b=lo
    e,f,g=hi
    ints=[(-e,-d),(a,f),(b,g),(d-f-g,e-a-b)]
    lines=[lower(*interval) for interval in ints]
    L=sum(k for k,r in lines)
    slopes=[r for k,r in lines]
    ml=[slopes[3]-slopes[0],slopes[1]-slopes[3],slopes[2]-slopes[3]]
    if L+sum(min(v*l,v*h) for v,(l,h) in zip(ml,box))>=goal:
        counts['row']+=1
        return
    p,q=F(0),F(1)
    for d,a,b in product(*box):
        g=L+ml[0]*d+ml[1]*a+ml[2]*b
        var=a*a+b*b+(d-a-b)**2-d*d/3
        h=min(-d*d-4*d*x/3+3*d-x*x/3+x+F(3,2) for x in [x0,X])-var/2
        # p <= weight <= q in weight*g+(1-weight)*h >= goal
        if g>h: p=max(p,(goal-h)/(g-h))
        if g<h: q=min(q,(goal-h)/(g-h))
        if (g==h and h<goal) or p>q: break
    else:
        counts['combination']+=1
        return
    corners=[]
    for d,a,b in product(*box):
        ds=[-d,a,b,d-a-b]
        f=[c+t*D for D,(c,t) in zip(ds,lines)]
        corners.append((d,ds,f,sum(f)))
    for B in Bs:
        if any(z-f[0]+boost(d,B)<goal for d,ds,f,z in corners): continue
        if all(z-f[i]+high(d,ds[i],B)>=goal for d,ds,f,z in corners for i in range(1,4)):
            counts['extended']+=1
            return
    for B in Bs:
        if any(z-f[0]+partial(d,ds[1],B,hi[0])<goal for d,ds,f,z in corners): continue
        if all(z-f[i]+high(d,ds[i],B)>=goal for d,ds,f,z in corners for i in range(2,4)):
            counts['partial']+=1
            return
    if hi[1]<=0:
        found=[]
        for j in (0,1):
            for B in reversed(Bs):
                if any(z-f[j]+boost(-ds[j],B)<goal for d,ds,f,z in corners): continue
                if all(z-f[i]+high(-ds[j],ds[i],B)>=goal for d,ds,f,z in corners for i in (2,3)):
                    found.append(B)
                    break
        if len(found)==2 and all(sum(found)-1-X/3-(ds[0]+ds[1])/2>F(1,5) and z+F(3,25)>=goal for d,ds,f,z in corners):
            counts['both']+=1
            return
    assert depth<55,(box,[float(v) for v in lo],float(L+sum(min(v*l,v*h) for v,(l,h) in zip(ml,box))))
    counts['split']+=1
    i=max(range(3),key=lambda j:hi[j]-lo[j])
    m=(lo[i]+hi[i])/2
    for part in [(lo[i],m),(m,hi[i])]:
        visit(box[:i]+[part]+box[i+1:],depth+1)
if __name__=='__main__':
    H=F(61,200)
    visit([(F(0),H),(-H,H/3),(-H,H)])
    print(counts)
    assert sum(counts.values())==2*counts['split']+1
    print('PASS')

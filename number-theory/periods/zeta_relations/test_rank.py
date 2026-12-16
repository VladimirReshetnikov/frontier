"""Exact checks of the discrete invariants, independent of period hypotheses."""
from zeta_rank import Rank, base_change
from json import load

def mon(*terms, pi=0):
    return dict(terms=list(terms),pi=pi)

def z(K,s):
    return mon((K,s,1))

def pair(K):
    return mon((K,2,1),(K,3,1))

def check(name,r,L,expected):
    rep = r.report(L)
    ranks = tuple(rep[k] for k in ('trdeg_over_Qbar','trdeg_over_Qbar_pi',
                                    'linear_rank_Q','linear_rank_Qbar','linear_rank_Qbar_pi'))
    if ranks != expected:
        raise ValueError((name, expected, rep))
    print(f"{name:38} {ranks}")

if __name__ == '__main__':
    print("Example                                 trdeg(Qbar,Qbar(pi)), ranks(Q,Qbar,Qbar(pi))")
    with open("example.json", encoding="utf-8") as f:
        a = load(f)
    r = Rank(a["fields"])
    check("Supplied example", r, a["products"],(3,3,4,3,3))
    check("Two imaginary quadratics, n=3", r,[z("i",3),z("w",3)],(1,1,2,1,1))
    check("Their paired products", r,[pair("i"),pair("w")],(2,2,2,2,2))
    check("Zero and pole coefficients", r,[mon(),z("Q",0),z("Q",1),z("i",0),
          z("i",1),z("w",1),mon(pi=1)],(1,0,3,2,1))
    check("Binary heights", r,[z("Q",2**1024),mon(pi=2**1024)],(1,0,1,1,1))
    check("Functional equation",r,[z("i",2),mon(("i",-1,1),pi=3)],(1,1,1,1,1))
    r = Rank({"Q":[1,0],"a":[1,0,-2],"b":[1,0,-3],"c":[1,0,-6],"F":[1,0,-10,0,1]})
    check("Real biquadratic product identity", r,
          [pair(k) for k in r.names],(4,4,5,5,5))
    check("Two sides of the identity",r,
          [mon(("F",3,1),("Q",3,2)),mon(("a",3,1),("b",3,1),("c",3,1))],(1,1,1,1,1))
    check("Real biquadratic unit regulators", r,
          [z(k,0) for k in r.names],(3,3,5,5,5))
    r = Rank({"Q":[1,0],"a":[1,0,3],"b":[1,0,0,-2],"E":[1,0,9,-4,27,36,31]})
    if r.counts[3,3] != (6,1,2) or r.counts[2,2] != (2,1,1):
        raise ValueError("Unexpected S3 orbit counts")
    check("S3 paired products",r,[pair(k) for k in r.names],(3,3,4,4,4))
    check("S3 weight two",r,[z(k,2) for k in r.names],(3,2,4,4,4))
    check("S3 weight three",r,[z(k,3) for k in r.names],(3,2,4,4,3))
    r = Rank({"m":[1,0,7],"im":[1,0,16,0,36],"wm":[1,0,20,0,16]})
    check("Common base change by sqrt(-7)",r,[z(k,1) for k in r.names],(3,2,3,3,3))
    p,ff = base_change(a["fields"])
    if p!=5:
        raise ValueError("Unexpected choice of auxiliary prime")
    check("Automatic base change by sqrt(-5)",Rank(ff),[z(k,1) for k in ff],(3,2,3,3,3))
    r = Rank({"P":[1,0,0,0,0,0,-7,3],"L":[1,0,0,14,0,-42,-21,9]})
    if r.counts[0,0]!=r.counts[0,1] or r.counts[0,1]!=r.counts[1,1]:
        raise ValueError("Unequal septic characters")
    for i in [0,1]:
        if sorted(f.degree() for f in r.factors[i,i][1]) != [7,42]:
            raise ValueError("Unexpected self-pair orbit sizes")
    cross = sorted(f.degree() for f in r.factors[0,1][1])
    if cross != [21,28]:
        raise ValueError(cross)
    check("Septic pair, orbit sizes 21 and 28",r,[pair("P"),pair("L")],(1,1,1,1,1))
    print("All checks passed.")

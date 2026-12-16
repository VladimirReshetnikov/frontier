"""Generate a spaced checkpoint plan and optional SMT-LIB 2 real formula.
A satisfiable formula witnesses KNOTTED. No SMT solver is required or run.
"""
import argparse
import json
from pathlib import Path
from vendor.diagram import Diagram
from vendor.two_meridian import two_meridian_decide


def plan(D):
    n=D.crossings
    if n==0: return dict(c=0,b=0,seeds=[],over=[],L=0,segments=[])
    # Arc i begins just after undercrossing i in traversal order.
    walk=D.traversal()
    assert walk[0]%2==0
    at=-1
    over={}
    under=[]
    for x in walk:
        if x%2==0:
            at+=1
            under.append(x//4)
        else: over[x//4]=at
    # The step i -> i+1 is at undercrossing i+1 modulo n.
    on=[over[under[(i+1)%n]] for i in range(n)]
    marks=sorted(set(on))
    b=len(marks)
    L=(n+b-1)//b
    seeds=[]
    for i,j in zip(marks,marks[1:]+[marks[0]+n]):
        seeds.extend(t%n for t in range(i,j,L))
    seeds.sort()
    segments=[[i,j-i] for i,j in zip(seeds,seeds[1:]+[seeds[0]+n])]
    assert max(d for i,d in segments)<=L and len(seeds)<=2*b
    assert set(seeds)>=set(on)
    return dict(c=n,b=b,L=L,seeds=seeds,over=on,segments=segments)


def formula(D):
    p=plan(D)
    n=p['c']
    if not n: return "(set-logic QF_NRA)\n(assert false)\n(check-sat)\n"
    out=['(set-logic QF_NRA)']
    seeds=p['seeds']
    values={seeds[0]:['0.0','0.0','1.0']}
    def total(items):
        items=list(items)
        return '(+ '+' '.join(items)+')' if len(items)>1 else (items[0] if items else '0.0')
    def sq(x): return f'(* {x} {x})'
    errors=[]
    transverse=[]
    for i in seeds[1:]:
        values[i]=[f'a{i}_{t}' for t in range(3)]
        for x in values[i]:
            out.append(f'(declare-const {x} Real)')
        errors.append(sq('(- '+total(map(sq,values[i]))+' 1.0)'))
        transverse.extend(map(sq,values[i][:2]))
    for start,length in p['segments']:
        w=values[start]
        for j in range(length):
            e=(start+j)%n
            x=values[p['over'][e]]
            dot=total(f'(* {u} {v})' for u,v in zip(x,w))
            out.append(f'(define-fun d{e} () Real {dot})')
            names=[]
            for k,(u,v) in enumerate(zip(x,w)):
                name=f'z{e}_{k}'
                out.append(f'(define-fun {name} () Real (- (* 2.0 d{e} {u}) {v}))')
                names.append(name)
            w=names
        goal=values[(start+length)%n]
        errors.extend(sq(f'(- {u} {v})') for u,v in zip(w,goal))
    out.extend([f'(assert (= {total(errors)} 0.0))',f'(assert (> {total(transverse)} 0.0))','(check-sat)'])
    return '\n'.join(out)+'\n'


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input',type=Path)
    ap.add_argument('--smt',type=Path)
    a=ap.parse_args()
    D=Diagram.from_json(json.loads(a.input.read_text()))
    p=plan(D)
    p['two_seed_status']=two_meridian_decide(D,seconds=None,max_attempts=None,max_work=None)['status']
    if a.smt:
        with a.smt.open('x') as f: f.write(formula(D))
    print(json.dumps(p,indent=2))

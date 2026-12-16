"""Branching traces with identical samples and retained versions for each class."""
from adapters import *
def ops_for(n,seed,length):
    r=random.Random(seed)
    return [(*sorted(r.sample(range(n+1),2)),r.randrange(n)) for _ in range(length)]

def run(t,ops,name,kind):
    hist=[t]
    total=0
    for j,(i,r,p) in enumerate(ops):
        x=hist[j//2] if j%7==0 else hist[-1]
        if kind=='push':
            y=x.push_back(j) if name=='APFT' else x.push_right(j)
        elif j%3==0:
            y=x.reverse_range(i,r)
        elif j%3==1:
            y=x.apply_range(i,r,(-1,4))
        else:
            l,u=x.split_at(p)
            y=type(x).concat(u,l)
        total+=y.get(p) if name=='APFT' else y[p]
        total+=y.query_range(i,r)
        hist.append(y)
    return total,hist

def oracle(a,ops,kind):
    h=[a]
    total=0
    for j,(i,r,p) in enumerate(ops):
        x=h[j//2] if j%7==0 else h[-1]
        if kind=='push': y=x+[j]
        elif j%3==0: y=x[:i]+x[i:r][::-1]+x[r:]
        elif j%3==1: y=x[:i]+[4-z for z in x[i:r]]+x[r:]
        else: y=x[p:]+x[:p]
        total+=y[p]+sum(y[i:r])
        h.append(y)
    return total,h[-1]

def measure(n,kind,seed,w,models):
    ops=ops_for(n,seed,256)
    a=[(17*i+43)%251 for i in range(n)]
    score,expected=oracle(a,ops,kind)
    order=list(models)
    random.Random(seed+n).shuffle(order)
    results={}
    for name in order:
        t=build(name,a)
        assert t.to_list()==a
        gc.collect()
        start=time.perf_counter_ns()
        val,hist=run(t,ops,name,kind)
        elapsed=time.perf_counter_ns()-start
        assert val==score and hist[-1].to_list()==expected and hist[0].to_list()==a
        results[name]=round(elapsed/256000,3)
        del hist,t
    w.writerow([n,kind,seed,'-'.join(order),score]+[results[m] for m in models])
    sys.stdout.flush()

if __name__=='__main__':
    if not __debug__: raise RuntimeError('enable assertions')
    models=['APFT','SJ3','Ladder','C0','C1','T0','T1']
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow(['n','trace','seed','order','score']+models)
    for n in (1024,16384,65536):
        for kind in ['mixed','push']:
            for seed in range(830,837):
                measure(n,kind,seed,w,models)

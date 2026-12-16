"""Balanced assembly of independent fragments, all versions retained."""
from adapters import *
def setup(name,raw):
    p=make_affine_sum_monoid()
    if name=='APFT':
        a=Sum()
        return [apft.ActedPersistentFingerTree.from_iterable(a,x) for x in raw]
    if name=='SJ3': return [DeepJoin.from_list(x,p,3) for x in raw]
    if name=='Ladder': return [Ladder.from_list(x,p,3) for x in raw]
    if name=='DSD':
        a=ds.make_affine_sum_monoid()
        return [ds.DirectSparseDeque.from_list(x,a) for x in raw]
    cls=TideSeq if name[0]=='T' else TideTree
    return [cls.from_list(x,p,int(name[1])) for x in raw]

def reduce(name,parts):
    hist=[]
    z=0
    while len(parts)>1:
        parents=[]
        for x,y in zip(parts[::2],parts[1::2]):
            n=len(x)
            if name=='list':
                v=x+y
                z+=v[n]+sum(v[n//2:n+n//2])
            else:
                v=type(x).concat(x,y)
                z+=v.get(n) if name=='APFT' else v[n]
                z+=v.query_range(n//2,n+n//2)
            parents.append(v)
        hist.append(parents)
        parts=parents
    return z,hist

def run(w):
    names=['APFT','DSD','SJ3','Ladder','C0','C1','T0','T1']
    w.writerow(['length','blocks','seed','order','checksum']+names)
    for n in (16,64,256):
        for seed in range(830,837):
            r=random.Random(seed)
            raw=[[r.randrange(251) for _ in range(n)] for _ in range(128)]
            score,truth=reduce('list',raw)
            order=names[:]
            r.shuffle(order)
            times={}
            for name in order:
                parts=setup(name,raw)
                assert all(v.to_list()==x for v,x in zip(parts,raw))
                gc.collect()
                start=time.perf_counter_ns()
                v,h=reduce(name,parts)
                elapsed=time.perf_counter_ns()-start
                assert v==score
                assert all(z.to_list()==t for zs,ts in zip(h,truth) for z,t in zip(zs,ts))
                times[name]=round(elapsed/(1000*(len(parts)-1)),3)
                del parts,h
            w.writerow([n,128,seed,'-'.join(order),score]+[times[a] for a in names])
            sys.stdout.flush()

if __name__=='__main__':
    if not __debug__: raise RuntimeError('enable assertions')
    run(csv.writer(sys.stdout,lineterminator='\n'))

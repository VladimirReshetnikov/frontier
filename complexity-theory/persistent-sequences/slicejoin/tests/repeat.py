"""Paired, interleaved runs. Record all observations instead of a single ratio."""
import random,csv,sys,gc,statistics,time
from compare import build,verify
from deepjoin import DeepJoin
from slicejoin import make_affine_sum_monoid

def run(t,ops,name):
    hist=[t]
    ans=0
    for j,(i,r,p) in enumerate(ops):
        x=hist[j//2] if j%7==0 else hist[-1]
        if j%3==0:
            y=x.reverse_range(i,r)
        elif j%3==1:
            y=x.apply_range(i,r,(-1,4))
        else:
            l,u=x.split_at(p)
            y=type(x).concat(u,l)
        ans+=y.get(p) if name=='APFT' else y[p]
        ans+=y.query_range(i,r)
        hist.append(y)
    return ans,hist

def test(n,seed,w):
    r=random.Random(seed)
    items=[(17*i+43)%251 for i in range(n)]
    ops=[(*sorted(r.sample(range(n+1),2)),r.randrange(n)) for _ in range(256)]
    models=['SJ','APFT','SJ3']
    r.shuffle(models)
    obs={}
    for name in models:
        t=DeepJoin.from_list(items,make_affine_sum_monoid()) if name=='SJ3' else build(name,items)
        assert t.to_list()==items
        gc.collect()
        start=time.perf_counter_ns()
        val,hist=run(t,ops,name)
        elapsed=time.perf_counter_ns()-start
        obs[name]=(round(elapsed/256000,3),val,hist[-1].to_list())
        del hist,t
    assert obs['SJ'][1:]==obs['APFT'][1:]==obs['SJ3'][1:]
    w.writerow([n,seed,'-'.join(models),obs['SJ'][0],obs['SJ3'][0],obs['APFT'][0],obs['SJ'][1]])
    sys.stdout.flush()
if __name__=='__main__':
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow('n seed order SJ_us SJ3_us APFT_us checksum'.split())
    for n in (1024,4096,16384,65536):
        for seed in range(830,837): test(n,seed,w)

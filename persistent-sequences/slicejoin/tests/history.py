"""Steady histories rather than one request from a fresh parent."""
from compare import *
def measure(name,n,kind):
    rng=random.Random(413197+n)
    a=[(17*i+43)%251 for i in range(n)]
    t=build(name,a)
    op=[]
    for j in range(128):
        l,r=sorted(rng.sample(range(n+1),2))
        p=rng.randrange(n)
        op.append((l,r,p))
    def run():
        hist=[t]
        total=0
        for j,(i,r,p) in enumerate(op):
            x=hist[-1] if j%7 else hist[j//2]
            if kind=='push':
                y=x.push_back(j) if name=='APFT' else x.push_right(j)
            elif j%3==0:
                y=x.reverse_range(i,r)
            elif j%3==1:
                y=x.apply_range(i,r,(-1,4))
            else:
                lft,rgt=x.split_at(p)
                y=type(x).concat(rgt,lft)
            total+=y.get(p) if name=='APFT' else y[p]
            total+=y.query_range(i,r)
            hist.append(y)
        return hist,total
    def ref():
        hist=[a]
        total=0
        for j,(i,r,p) in enumerate(op):
            x=hist[-1] if j%7 else hist[j//2]
            if kind=='push': y=x+[j]
            elif j%3==0: y=x[:i]+x[i:r][::-1]+x[r:]
            elif j%3==1: y=x[:i]+[4-z for z in x[i:r]]+x[r:]
            else: y=x[p:]+x[:p]
            total+=y[p]+sum(y[i:r])
            hist.append(y)
        return hist,total
    expected,score=ref()
    h,val=run()
    assert val==score and all(x.to_list()==a for x,a in zip(h,expected)),(name,kind,n)
    peak=max(x.chunk_count() for x in h) if name=='SJ' else ''
    del h,expected
    timings=[]
    for _ in range(3):
        gc.collect()
        start=time.perf_counter_ns()
        h,val=run()
        timings.append((time.perf_counter_ns()-start)/128000)
        assert val==score
        del h
    return [name,n,kind,round(statistics.median(timings),3),peak,val]
if __name__=='__main__':
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow('variant n history us_per_edit_and_two_reads peak_SJ_pieces checksum'.split())
    for n in [1024,4096,16384]:
        for kind in ['mixed','push']:
            for nm in ('SJ','APFT','DSD','LLFD'):
                w.writerow(measure(nm,n,kind))
                sys.stdout.flush()

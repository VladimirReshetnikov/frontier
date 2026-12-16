"""Benchmark fixed operations, including the cost of observing a result."""
import csv,gc,os,random,statistics,sys,time
from pathlib import Path
from get_baselines import verify
ext=Path(os.environ.get('SJ_BASELINES','external')).resolve()
verify(ext)
sys.path.insert(0,str(ext))
import apft,direct_sparse_deque as ds,loglog_fusion_deque as ll,acted_fusion_spine_deque as af
from slicejoin import SliceJoin,make_affine_sum_monoid

class Sum(apft.ActedMonoid):
    is_commutative=True
    def empty_measure(self): return 0
    def measure_elem(self,x): return x
    def combine(self,x,y): return x+y
    def id_action(self): return (1,0)
    def compose_action(self,u,v): return u[0]*v[0],u[0]*v[1]+u[1]
    def act_elem(self,a,x): return a[0]*x+a[1]
    def act_measure(self,a,m,length): return a[0]*m+a[1]*length

def build(name,a):
    if name=='APFT':
        return apft.ActedPersistentFingerTree.from_iterable(Sum(),a)
    if name=='DSD':
        return ds.DirectSparseDeque.from_list(a,ds.make_affine_sum_monoid())
    if name=='SJ':
        return SliceJoin.from_list(a,make_affine_sum_monoid())
    t=(ll.LogLogFusionDeque.empty(ll.make_affine_sum_monoid()) if name=='LLFD'
       else af.ActedFusionSpineDeque.empty(af.make_affine_sum_monoid()))
    for x in a: t=t.push_right(x)
    return t

def timed(f,cap=512):
    # Keep GC settings fixed. Exclude the initial calibration run.
    s=time.perf_counter_ns()
    f()
    elapsed=max(1,time.perf_counter_ns()-s)
    times=min(cap,max(1,1500000//elapsed))
    rows=[]
    for _ in range(5):
        start=time.perf_counter_ns()
        for j in range(times): f()
        rows.append((time.perf_counter_ns()-start)/times/1000)
    return round(statistics.median(rows),3)

def run(name,n):
    a=[(17*i+43)%251 for i in range(n)]
    gc.collect()
    s=time.perf_counter_ns()
    t=build(name,a)
    init=round((time.perf_counter_ns()-s)/1e6,3)
    assert t.to_list()==a
    k=n//8
    get=(lambda t,i:t.get(i)) if name=='APFT' else (lambda t,i:t[i])
    cat=lambda t,u:type(t).concat(t,u)
    def split():
        x,y=t.split_at(k)
        return x.measure_all(),y.measure_all()
    def turn():
        x=t.reverse_range(0,k)
        return x.measure_all(),get(x,k//2)
    def dup():
        x=cat(t,t)
        return x.measure_all(),get(x,n)
    def tagged():
        p=t.apply_all((2,1))
        x=p.push_back(7) if name=='APFT' else p.push_right(7)
        return x.measure_all(),get(x,n//3)
    def pop():
        if name=='APFT':
            return t.pop_back()
        return t.pop_right()
    rng=random.Random(n+691)
    pts=[rng.randrange(n) for _ in range(128)]
    ranges=[sorted(rng.sample(range(n+1),2)) for _ in range(64)]
    def index(): return sum(get(t,i) for i in pts)
    def query(): return sum(t.query_range(i,j) for i,j in ranges)
    assert index()==sum(a[i] for i in pts)
    assert query()==sum(sum(a[i:j]) for i,j in ranges)
    assert dup()==(sum(a)*2,a[0])
    assert tagged()==(sum(a)*2+n+7,2*a[n//3]+1)
    if name!='AFSD':
        assert split()==(sum(a[:k]),sum(a[k:]))
        assert turn()==(sum(a),a[k-1-k//2])
        assert t.reverse_range(0,k).to_list()==a[:k][::-1]+a[k:]
    assert t.to_list()==a
    index_time=round(timed(index,100)/len(pts),3)
    range_time=round(timed(query,50)/len(ranges),3)
    return [name,n,init,index_time,range_time,
            timed(split) if name!='AFSD' else '', timed(turn) if name!='AFSD' else '',
            timed(dup), timed(tagged),timed(pop)]

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow('variant n build_ms index_us range_us split_us reverse_us concat_us action_push_us pop_us'.split())
    for n in (256,1024,4096,16384):
        for name in ('DSD','SJ','APFT','LLFD','AFSD'):
            w.writerow(run(name,n))
            sys.stdout.flush()

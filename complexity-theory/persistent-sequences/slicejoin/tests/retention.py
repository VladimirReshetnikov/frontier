"""Trace bytes of reachable Python allocations while pinning a tiny slice."""
import tracemalloc,gc,csv,sys
from slicejoin import SliceJoin,make_affine_sum_monoid

def current():
    gc.collect()
    return tracemalloc.get_traced_memory()[0]
def sample(n):
    am=make_affine_sum_monoid()
    gc.collect()
    tracemalloc.start()
    t=SliceJoin.from_list(range(n),am)
    full=current()
    v=t.slice(n//3,n//3+7)
    assert t._v.b is v._v.b
    del t
    pinned=current()
    v=v.compact()
    detached=current()
    assert v.to_list()==list(range(n//3,n//3+7))
    tracemalloc.stop()
    return [n,full,pinned,detached]
if __name__=='__main__':
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow('n full_bytes seven_visible_bytes compact_bytes'.split())
    for n in (1024,4096,16384,65536): w.writerow(sample(n))

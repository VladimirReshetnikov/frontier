"""Run the upstream DSD tests unmodified, then substitute the candidate class."""
import sys, os, json, csv
from get_baselines import verify
ext=os.environ.get('SJ_BASELINES','external')
verify(ext)
sys.path.insert(0,ext)
import direct_sparse_deque as ds
from slicejoin import SliceJoin
import test_direct_sparse_deque as checks

def upstream():
    for cls in (ds.DirectSparseDeque,SliceJoin):
        print('Testing',cls.__name__,flush=True)
        checks.DirectSparseDeque=cls
        checks.test_dsd_full_fuzz()
        checks.test_dsd_large_scale_and_cdfr()

def counters():
    from dataclasses import replace
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow(('n','method','operation','element_lifts','monoid_products'))
    for n in [256,1024,4096,16384,65536]:
        for cls in (ds.DirectSparseDeque,SliceJoin):
            z=[0,0]
            def lift(x):
                z[0]+=1
                return x
            def mul(x,y):
                z[1]+=1
                return x+y
            am=replace(ds.make_affine_sum_monoid(),m_elem=lift,m_combine=mul)
            t=cls.from_list(range(n),am)
            w.writerow([n,cls.__name__,'build',*z])
            for key,f in [('split',lambda:t.split_at(n//8)),
                          ('turn',lambda:t.reverse_range(0,n//8)),
                          ('concat',lambda:cls.concat(t,t)),
                          ('pop',lambda:t.pop_right()),
                          ('range',lambda:t.query_range(1,n-1))]:
                z[:]=[0,0]
                result=f()
                w.writerow([n,cls.__name__,key,*z])
            assert result==(n-2)*(n-1)//2

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    if '--counters' in sys.argv: counters()
    else: upstream()

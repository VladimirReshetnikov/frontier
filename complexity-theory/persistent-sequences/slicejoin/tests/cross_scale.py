"""Two independent bulk parents of lengths n and n/16. Both join orders."""
from compare import ds,timed,verify,SliceJoin
from deepjoin import DeepJoin
from dataclasses import replace
import csv,sys

def one(n,cls,right_small):
    a=list(range(n))
    b=list(range(-n//16,0))
    if not right_small: a,b=b,a
    cnt=[0,0]
    def lift(x):
        cnt[0]+=1
        return x
    def mul(x,y):
        cnt[1]+=1
        return x+y
    def build(am):
        return cls.from_list(a,am),cls.from_list(b,am)
    m=ds.make_affine_sum_monoid()
    t,u=build(replace(m,m_elem=lift,m_combine=mul))
    cnt[:]=[0,0]
    r=cls.concat(t,u)
    assert r.to_list()==a+b
    del r,t,u
    t,u=build(m)
    def op():
        v=cls.concat(t,u)
        return v.measure_all(),v[len(a)]
    assert op()==(sum(a)+sum(b),b[0])
    return [n,cls.__name__,'right' if right_small else 'left',*cnt,timed(op)]
if __name__=='__main__':
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow('larger_n method smaller_side lifts products us'.split())
    for n in (1024,4096,16384,65536):
        for right in (True,False):
            for cls in (ds.DirectSparseDeque,SliceJoin,DeepJoin):
                w.writerow(one(n,cls,right))
                sys.stdout.flush()

"""Benchmark fixed operations, including the cost of observing a result."""
import csv,gc,os,random,statistics,sys,time
from pathlib import Path
from get_baselines import verify
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'comparison'))
from tideseq import TideSeq,TideTree
from deepjoin import DeepJoin
from ladder import Ladder
ext=Path(os.environ.get('SJ_BASELINES','external')).resolve()
verify(ext)
sys.path.insert(0,str(ext))
import apft,direct_sparse_deque as ds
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
    if name in ('T0','T1','C0','C1','T2'):
        return (TideSeq if name[0]=='T' else TideTree).from_list(a,make_affine_sum_monoid(),int(name[1]))
    if name=='SJ3':
        return DeepJoin.from_list(a,make_affine_sum_monoid())
    if name=='Ladder':
        return Ladder.from_list(a,make_affine_sum_monoid())
    if name=='APFT':
        return apft.ActedPersistentFingerTree.from_iterable(Sum(),a)
    if name=='DSD':
        return ds.DirectSparseDeque.from_list(a,ds.make_affine_sum_monoid())
    if name=='SJ':
        return SliceJoin.from_list(a,make_affine_sum_monoid())
    raise ValueError(name)

"""Time two extra fixed depths with the comparison harness."""
import csv,sys
import compare,history
from deepjoin import DeepJoin
from slicejoin import make_affine_sum_monoid
def build(name,a):
    return DeepJoin.from_list(a,make_affine_sum_monoid(),int(name[-1]))
compare.build=history.build=build
if __name__=='__main__':
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow('variant,n,build_ms,index_us,range_us,split_us,reverse_us,concat_us,action_push_us,pop_us,mixed_us,push_us'.split(','))
    for n in [1024,4096,16384]:
        for name in ('SJ3','SJ4'):
            w.writerow(compare.run(name,n)+[history.measure(name,n,t)[3] for t in ('mixed','push')])
            sys.stdout.flush()

"""Read paths, repeated branching at a single version and whole-action effects."""
from adapters import *
def trial(name,n):
    a=[(17*i+43)%251 for i in range(n)]
    t=build(name,a)
    assert t.to_list()==a
    r=random.Random(n+691)
    points=[r.randrange(n) for _ in range(128)]
    ranges=[sorted(r.sample(range(n+1),2)) for _ in range(64)]
    def point(): return sum(t.get(i) if name=='APFT' else t[i] for i in points)
    def rangesum(): return sum(t.query_range(i,j) for i,j in ranges)
    def dup():
        z=type(t).concat(t,t)
        return z.measure_all(),z.get(n) if name=='APFT' else z[n]
    def push():
        z=t.apply_all((-1,4))
        y=z.push_back(19) if name=='APFT' else z.push_right(19)
        return y.measure_all(),y.get(n//2) if name=='APFT' else y[n//2]
    def pop():
        z,y=t.pop_back() if name=='APFT' else t.pop_right()
        return z.measure_all(),y
    def cut():
        x,y=t.split_at(n//8)
        return x.measure_all(),y.measure_all()
    assert point()==sum(a[i] for i in points)
    assert rangesum()==sum(sum(a[i:j]) for i,j in ranges)
    assert dup()==(sum(a)*2,a[0])
    assert push()==(4*n-sum(a)+19,4-a[n//2])
    assert cut()==(sum(a[:n//8]),sum(a[n//8:]))
    assert pop()==(sum(a)-a[-1],a[-1])
    def measure(f,reps):
        t0=time.perf_counter_ns()
        f()
        m=max(1,min(256,2000000//max(time.perf_counter_ns()-t0,1)))
        values=[]
        for _ in range(7):
            t0=time.perf_counter_ns()
            for j in range(m): f()
            values.append((time.perf_counter_ns()-t0)/(1000*m*reps))
        return round(statistics.median(values),3)
    return [measure(f,k) for f,k in ((point,128),(rangesum,64),(dup,1),(push,1),(pop,1),(cut,1))]

if __name__=='__main__':
    if not __debug__: raise RuntimeError('enable assertions')
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow('n method index range self_join act_push pop split'.split())
    for n in (1024,16384,65536):
        for name in ('APFT','SJ3','Ladder','C0','C1','T0','T1'):
            w.writerow([n,name]+trial(name,n))
            sys.stdout.flush()

"""Illustrative single-process Python timings. Run from the archive root."""
import gc,math,platform,random,statistics,time,json
from ranksort import Version

def median_batch(fn,iterations):
    timings=[]
    for _ in range(5):
        gc.collect()
        start=time.perf_counter_ns()
        fn()
        timings.append((time.perf_counter_ns()-start)/(iterations*1000))
    return round(statistics.median(timings),2)

def branch(w):
    n=1<<w
    a=list(range(0,n,2))+list(range(1,n,2))
    v=Version.build(a,w)
    def algorithm():
        ans=[]
        for d in range(16):
            t=v.sort(0,n-d)
            ans.append(t.get(n//3))
        return ans
    def native():
        ans=[]
        for d in range(16):
            t=sorted(a[:n-d])+a[n-d:]
            ans.append(t[n//3])
        return ans
    assert algorithm()==native()
    return dict(n=n,index_us=median_batch(algorithm,16),list_us=median_batch(native,16))

def mixed(w):
    n=1<<w
    k=math.isqrt(n)
    ops=[]
    rng=random.Random(20261212+w)
    a=list(range(n))
    rng.shuffle(a)
    v=Version.build(a,w)
    for j in range(5*k):
        i=rng.randrange(n//4)
        e=n-rng.randrange(n//4)
        if j%5==0: op=('sort',i,e,bool(j%2))
        if j%5==1: op=('copy',i,e,n-e)
        if j%5==2: op=('rev',i,e)
        if j%5==3: op=('clip',i,e,rng.randrange(n//4),n-1-rng.randrange(n//4))
        if j%5==4: op=('move',i,e,rng.randrange(n-e+i+1))
        ops.append(op)
    def algorithm():
        t=v
        for op in ops:
            t=t._edit(op)
        return t
    def native():
        t=a
        for kind,i,j,*p in ops:
            y=t.copy()
            if kind=='sort': y[i:j]=sorted(t[i:j],reverse=p[0])
            if kind=='copy': y[i:j]=t[p[0]:p[0]+j-i]
            if kind=='rev': y[i:j]=t[i:j][::-1]
            if kind=='clip': y[i:j]=[min(p[1],max(p[0],z)) for z in t[i:j]]
            if kind=='move':
                del y[i:j]
                y[p[0]:p[0]]=t[i:j]
            t=y
        return t
    assert algorithm().materialize()==native()
    return dict(n=n,index_us=median_batch(algorithm,len(ops)),list_us=median_batch(native,len(ops)))

if __name__=='__main__':
    print(json.dumps(dict(python=platform.python_version(),platform=platform.machine(),
                          branch=[branch(w) for w in range(8,17,2)],
                          mixed=[mixed(w) for w in range(8,13,2)]),indent=2))

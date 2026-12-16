import random,json,collections
from light import Light,Job,Sorting

stats=collections.Counter()
rng=random.Random(2306007)

def test(n,k,w,steps):
    a=[rng.randrange(1<<w) for _ in range(n)]
    v=Light.build(a,w,k)
    saved=[]
    for t in range(steps):
        if t%37==0 and saved:
            v,a=rng.choice(saved)
            stats['forks']+=1
        if t%5==0:
            saved.append((v,a))
        i,j=sorted(rng.choices(range(n+1),k=2))
        if rng.random()<.25:i,j=0,n
        y=a.copy()
        x=rng.randrange(7)
        if x<=1:
            op=('sort',i,j,bool(x))
            y[i:j]=sorted(a[i:j],reverse=bool(x))
        if x in [2,3]:
            l,r=sorted(rng.choices(range(1<<w),k=2))
            op=('clip',i,j,l,r)
            y[i:j]=[min(r,max(l,z)) for z in y[i:j]]
        if x==4:
            op=('rev',i,j)
            y[i:j]=a[i:j][::-1]
        if x==5:
            p=rng.randrange(n-j+i+1)
            op=('move',i,j,p)
            del y[i:j]
            y[p:p]=a[i:j]
        if x==6:
            j=min(j,i+(n+k-1)//k)
            p=rng.randrange(n-j+i+1)
            op=('copy',i,j,p)
            y[i:j]=a[p:p+j-i]
        v=v.edit(op)
        a=y
        stats['updates']+=1
        for _ in range(3):
            i,j=sorted(rng.choices(range(n+1),k=2))
            z=rng.randrange((1<<w)+1)
            assert v.count_lt(i,j,z)==sum(u<z for u in a[i:j])
            stats['thresholds']+=1
        if t%4==0:
            i,j=sorted(rng.sample(range(n+1),2))
            r=rng.randrange(j-i)
            assert v.quantile(i,j,r)==sorted(a[i:j])[r]
            stats['quantiles']+=1
        if t%33==0 or t==steps-1:
            idx=rng.randrange(n)
            assert v.get(idx)==a[idx]
            old,b=rng.choice(saved)
            assert old.get(idx)==b[idx]
            stats['reads']+=2
    try: v.edit(('copy',0,n+1,0))
    except IndexError: pass
    else: raise AssertionError

def pause_check():
    # Run a frozen job one microstep at a time. Repeat selected suspended
    # states and verify that both continuations yield the same checkpoint.
    n=127
    a=[i*37%n for i in range(n)]
    v=Light.build(a,7,n).edit(('sort',0,n,False))
    j=Job(v.base,v.tape,type(v.base)(7,n.bit_length()))
    saved=[]
    while j.out.size<n:
        if isinstance(j.tree,Sorting) and len(j.tree.stack)>=5 and len(saved)<5:
            saved.append(j)
        j=j.step()
        stats['job_steps']+=1
    assert len(saved)==5
    for j in saved:
        while j.out.size<n: j=j.step()
        assert [j.out.value(i) for i in range(n)]==sorted(a)
        stats['inside_merge_restarts']+=1

if __name__=='__main__':
    if not __debug__: raise RuntimeError('assertions required')
    for args in [(1,1,1,200),(3,2,2,300),(11,1,6,500),(26,6,7,850),
                 (51,20,6,710),(80,80,8,480),(113,13,10,340)]:
        test(*args)
    pause_check()
    print(json.dumps(dict(stats),sort_keys=True,indent=2))

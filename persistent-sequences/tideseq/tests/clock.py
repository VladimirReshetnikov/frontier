"""Observe actual job steps across each epoch without mutating a saved job."""
import tideseq as s
import random, csv, sys
am=s.make_affine_sum_monoid()

def audit(t):
    e=t._e
    if not e: return
    assert e.ticks==0
    job=e.job
    count=0
    while not isinstance(job,s._Done):
        job=job()
        count+=1
    a,c,b=job.value
    assert 3*e.m<=s._size(a)<=5*e.m
    assert 3*e.m<=s._size(b)<=5*e.m
    assert count<=(68 if e.heavy else 6)*e.m
    assert s._size(a)+c.n+s._size(b)==len(t)
    return count

def run(k,power):
    t=s.TideTree.from_list([0],am,k)
    for i in range(power): t=t.concat(t)
    n=len(t)
    t=t.with_ends()
    assert t.as_tree().measure_all()==0
    peaks=[0,0]
    contributions=[0,0]
    by_tick=0
    mind=1000
    maxd=0
    m=t._e.m
    for j in range(200):
        assert t._e.ticks==0
        heavy=int(t._e.heavy)
        contributions[heavy]+=1
        todo=audit(t)
        peaks[heavy]=max(peaks[heavy],todo)
        todo0=todo
        period=t._e.m
        mind=min(mind,period)
        maxd=max(maxd,period)
        for i in range(period):
            # All values stay zero. The operations move both thresholds.
            pos=j%10
            if pos<3: t=t.push_right(0)
            elif pos<6: t=t.pop_left()[1]
            elif pos<8: t=t.push_left(0)
            else: t=t.pop_right()[0]
            if (j+i)%13==0: t=t.reverse().apply_all((0,0))
            quota=80 if heavy else 8
            used=min(todo,quota)
            by_tick=max(by_tick,used)
            todo-=used
            if i+1<period:
                assert isinstance(t._e.job,s._Done)==(todo==0)
        assert todo==0
        assert t.measure_all()==0 and t[len(t)//2]==0
        if j%11==0:
            c=t.as_tree()
            assert len(c)==len(t) and c.measure_all()==0
            q=c.with_ends()
            assert q[0]==q[-1]==0 and q.query_range(1,len(q)-1)==0
            assert s._period(len(q),k)==(q._e.m,q._e.w)
    return [k if type(k) is int else 'cap'+str(k.limit),power,m,mind,maxd,*contributions,*peaks,by_tick]

if __name__=='__main__':
    if not __debug__: raise RuntimeError('enable assertions')
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow('profile log2_n initial_m min_m max_m stable_epochs transfer_epochs max_stable_steps max_transfer_steps max_steps_in_tick'.split())
    for k in (0,1,2,s.Cap(9),s.Cap(12)):
        for j in (10,16,30,45,60):
            out.writerow(run(k,j))
            sys.stdout.flush()

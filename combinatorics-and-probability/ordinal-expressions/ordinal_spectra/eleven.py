"""Verify the two eleven-summand witnesses directly by ordinal addition."""
from math import factorial


def add(x,y):
    i = next(i for i,a in enumerate(y) if a)
    return x[:i]+(x[i]+y[i],)+y[i+1:]


def all_sums(rows):
    # Sum distributions for every subset. Choose each possible final label.
    tables = [{(0,)*len(rows[0]): 1}]
    for mask in range(1,1<<len(rows)):
        d = {}
        for i,y in enumerate(rows):
            if mask >> i & 1:
                for x,val in tables[mask ^ (1<<i)].items():
                    z = add(x,y)
                    d[z]=d.get(z,0)+val
        tables.append(d)
    return tables[-1]


if __name__=='__main__':
    assert __debug__
    tails=[(1,0),(32,1),(70,0),(110,0),(150,0)]
    for target in (6553,6552):
        rows=[(1,0,0,0)]
        rows+=[(0,w)+r for w,r in zip([1,2,4,8,15],tails)]
        rows+=[(0,0,1<<j,j+1) for j in range(5)]
        assert all(add(x,y)!=add(y,x) for i,x in enumerate(rows) for y in rows[:i])
        d=all_sums(rows)
        assert len(d)==target and sum(d.values())==factorial(11)
        print('permutations',sum(d.values()),'support',len(d),'largest fiber',max(d.values()))
        tails[1],tails[4]=tails[4],tails[1]

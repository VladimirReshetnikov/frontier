"""A graph of implied right multiplications. Vertices are formal positions."""
from collections import defaultdict

def fold(a,depth=8,cap=30000,extend=0):
    n=len(a)
    if not n:
        raise ValueError("Handle the crossing-free circle separately")
    # Position 0 is the identity, and position x+1 is the letter x.
    edges=[(0,x,x+1) for x in range(n)]
    p=list(range(n+1))
    l=list(range(n))
    def f(x):
        while p[x]!=x:
            p[x]=p[p[x]]
            x=p[x]
        return x
    def g(x):
        while l[x]!=x:
            l[x]=l[l[x]]
            x=l[x]
        return x
    def merge(i,j):
        x,y=f(i),f(j)
        if x==y:return False
        p[max(x,y)]=min(x,y)
        return True
    def identify(i,j):
        x,y=g(i),g(j)
        if x==y:return False
        l[max(x,y)]=min(x,y)
        return True
    # Record letter classes, live positions and deferred requests.
    peaks=[]
    for r in range(depth+1):
        while True:
            changed=False
            neighbor=defaultdict(dict)
            letter={}
            for i,o,j in edges:
                x,h,y=f(i),g(o),f(j)
                changed |=merge(y,neighbor[x].setdefault(h,y))
                changed |=merge(x,neighbor[y].setdefault(h,x))
                changed |=identify(h,letter.setdefault((min(x,y),max(x,y)),h))
            if changed:continue
            # Each equality xy=zw is used from both ends and in both directions.
            rules=defaultdict(set)
            for i,o in enumerate(a):
                h,u,v=g(o),g(i),g((i+1)%n)
                for x,y,z,w in [(h,u,v,h),(v,h,h,u),(u,h,h,v),(h,v,u,h)]:
                    rules[x,y].add((z,w))
            frontier=set()
            added=[]
            for i,t in neighbor.items():
                for x,u in t.items():
                    for y,v in t.items():
                        for z,w in rules.get((x,y),()):
                            # u--x--i--y--v so u--z--?--w--v
                            if z in neighbor[u]:
                                q=neighbor[u][z]
                                if w in neighbor[v]:
                                    changed|=merge(q,neighbor[v][w])
                                else:added.append((v,w,q))
                            elif w in neighbor[v]:added.append((u,z,neighbor[v][w]))
                            else:frontier.add(min((u,z,v,w),(v,w,u,z)))
            if added:edges.extend(added)
            if not added and not changed:break
        nr=len(set(map(g,range(n))))
        peaks.append((nr,len(neighbor),len(frontier)))
        if nr==1 or not frontier or len(p)+len(frontier)>cap or r==depth:
            return peaks
        edges=[(i,o,j) for (i,j),o in letter.items()]
        if extend and (r+1)%extend==0:
            for i in list(neighbor):
                for x in range(n):
                    if x==g(x) and x not in neighbor[i] and any((x,j) in rules for j in neighbor[i]):
                        edges.append((i,x,len(p)))
                        p.append(len(p))
                if len(p)>cap:return peaks
        for i,x,j,y in sorted(frontier):
            k=len(p);p.append(k)
            edges.append((i,x,k));edges.append((k,y,j))
    return peaks


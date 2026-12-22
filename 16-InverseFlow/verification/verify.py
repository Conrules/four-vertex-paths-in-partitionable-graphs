"""Independent tests of the inverse-flow note. Python 3.10+, standard library.
Run with python -B verify.py in the directory containing the small graph6 files.
The definition is checked using ordinary integral maximum flow, not cut partitions.
"""
from collections import Counter, deque
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import random

def from_edges(n, edges):
    g=[set() for _ in range(n)]
    for u,v in edges:
        assert u != v and v not in g[u]
        g[u].add(v)
        g[v].add(u)
    return g

def graph6(s):
    n=ord(s[0])-63
    assert 3<=n<=11 and len(s)==1+(n*(n-1)//2+5)//6
    bits=''.join(f'{ord(c)-63:06b}' for c in s[1:])
    return from_edges(n, ((i,j) for j in range(n) for i in range(j)
                         if bits[j*(j-1)//2+i]=='1'))

def harary(k):
    n=1+k*(k+1)//2
    assert k>=2 and n*k%2==0
    e=[(u,(u+j)%n) for u in range(n) for j in range(1,k//2+1)]
    if k%2:
        e.extend((u,u+n//2) for u in range(n//2))
    return from_edges(n,e)

def many(k,seed):
    assert k%4==2
    n=1+k*(k+1)//2
    m=n//2
    t=2*((k-4)//8)
    assert t>=2
    a=(k-t)//2
    b=(m-k)//t
    r=m-b*t
    assert r>=k and b>=1 and 4*a-2>=k+k//2
    e=[(u,(u+j)%n) for u in range(n) for j in range(1,a+1)]
    rand=random.Random(seed)
    for i in range(t):
        for j in range(t):
            p=list(range(b))
            rand.shuffle(p)
            e.extend((i*b+u,m+j*b+p[u]) for u in range(b))
    e.extend((t*b+u,m+t*b+((u+j)%r)) for u in range(r) for j in range(t))
    g=from_edges(n,e)
    assert {len(q) for q in g}=={k}
    return g

def flow(g,s,t,deleted=None):
    # Unit-capacity arcs in both directions. Counterflow can always cancel.
    assert s!=t and deleted not in {s,t}
    lim=min(len(g[s])-(deleted in g[s]),len(g[t])-(deleted in g[t]))
    f=0
    used=set()
    while f<lim:
        prev={s:s}
        todo=deque([s])
        while todo and t not in prev:
            u=todo.popleft()
            for v in g[u]:
                if v!=deleted and v not in prev and (u,v) not in used:
                    prev[v]=u
                    todo.append(v)
                    if v==t:break
        if t not in prev:
            break
        v=t
        while v!=s:
            u=prev[v]
            if (v,u) in used:
                used.remove((v,u))
            else:
                used.add((u,v))
            v=u
        f+=1
    return f

def distribution(g,deleted=None):
    return Counter(flow(g,i,j,deleted) for i,j in combinations(range(len(g)),2)
                   if deleted not in (i,j))

def sigma(hist):
    return sum(Fraction(count,k) for k,count in hist.items())

def nontrivial_cut(g):
    n=len(g)
    return min(sum(len(g[i]-s) for i in s) for m in range(2,n//2+1)
               for p in combinations(range(n),m) for s in [set(p)])

def main():
    root=Path(__file__).resolve().parent
    accepted=set()
    for d in (2,4,6,8,10):
        records=(root/f'reg{d}.g6').read_text().splitlines()
        hist=Counter()
        count=0
        for s in records:
            g=graph6(s)
            assert len(g)==11 and {len(x) for x in g}=={d}
            values=[sigma(distribution(g,v)) for v in [None,*range(11)]]
            ok=len(set(values))==1
            if d==4:
                c=nontrivial_cut(g)
                hist[c]+=1
                assert ok==(c>=6)
            if ok:
                count+=1
                accepted.add(s)
        print('order 11, degree',d,'graphs',len(records),'solutions',count,
              'nontrivial minimum cut counts' if hist else '',dict(sorted(hist.items())) if hist else '')
    assert accepted==set((root/'sol4.g6').read_text().splitlines()) and len(accepted)==227
    for k in (2,4,5,6,8,9,10):
        g=harary(k)
        n=len(g)
        dist=distribution(g)
        assert dist=={k:n*(n-1)//2}
        # Check every deletion for small graphs. All vertices are equivalent by rotation.
        for v in range(n if k<=6 else 1):
            after=distribution(g,v)
            assert sigma(dist)==sigma(after)
            if k>=4:
                assert after=={k-1:k*(n-1)-k*(k+1)//2,k:(n-k-1)*(n-k-2)//2}
        print('degree',k,'order',n,'before',dict(dist),'after',dict(sorted(after.items())),
              'sum',sigma(dist))
    for k in (14,18,26,34):
        pairs=random.Random(k)
        for seed in range(5):
            g=many(k,seed)
            for _ in range(80):
                u,v,w=pairs.sample(range(len(g)),3)
                assert flow(g,u,v)==k
                assert flow(g,u,v,w)==k-int(w in g[u] or w in g[v])
        print('matching construction degree',k,': 5 graphs, 400 sampled triples passed')
if __name__=='__main__':
    main()

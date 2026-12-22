"""Produce and test explicit obstructions. Requires Python 3.10+ standard library."""
from pathlib import Path
from itertools import combinations
from collections import deque,Counter
from math import isqrt
import gzip
import json
from check import check,graph6

def augment(g,s,t):
    used=set()
    while True:
        par={s:s}
        q=deque([s])
        while q and t not in par:
            u=q.popleft()
            for v in sorted(g[u]):
                if v not in par and (u,v) not in used:
                    par[v]=u
                    q.append(v)
        if t not in par:
            side=set(par)
            break
        v=t
        while v!=s:
            u=par[v]
            if (v,u) in used:used.remove((v,u))
            else:used.add((u,v))
            v=u
    paths=[]
    while True:
        par={s:s}
        q=deque([s])
        while q:
            u=q.popleft()
            for v in sorted(g[u]):
                if (u,v) in used and v not in par:
                    par[v]=u
                    q.append(v)
        if t not in par:break
        p=[t]
        while p[-1]!=s:
            u=par[p[-1]]
            used.remove((u,p[-1]))
            p.append(u)
        paths.append(p[::-1])
    assert len(paths)==sum(len(g[i]-side) for i in side)
    return paths,side

def gomory_hu(g):
    n=len(g)
    parent=[0]*n
    w=[0]*n
    for s in range(1,n):
        t=parent[s]
        paths,side=augment(g,s,t)
        for v in side:
            if v and v!=s and parent[v]==t:
                parent[v]=s
        if t and parent[t] in side:
            parent[s]=parent[t]
            parent[t]=s
            w[s]=w[t]
            w[t]=len(paths)
        else:
            w[s]=len(paths)
    T=sorted(((w[i],i,parent[i]) for i in range(1,n)),reverse=True)
    # Check both the fundamental cut capacity and the endpoint minimum.
    for c,i,j in T:
        comp={i}
        for _ in range(n):
            for _,a,b in T:
                if (i,j)==(a,b):continue
                if a in comp or b in comp:comp.update([a,b])
        assert j not in comp and sum(len(g[v]-comp) for v in comp)==c
        assert len(augment(g,i,j)[0])==c
    return T

def deficit(w,k):
    return sum(w[:k])-k*k-sum(min(k,z-1) for z in w[k:])

def certify(s):
    g=graph6(s)
    n=len(g)
    T=gomory_hu(g)
    w=[e[0] for e in T]
    ks=list(range(1,n))
    for k in ks:
        assert deficit(w,k)<=(n-1-k)*(k-1)//(k+1)
    k=max(ks,key=lambda j:deficit(w,j))
    d=deficit(w,k)
    assert d>0 and d<=n+2-(isqrt(8*n-1)+1)
    h=max(k,sum(c>k for c in w))
    lab=list(range(n))
    for _,a,b in T[:h]:
        lab=[lab[a] if u==lab[b] else u for u in lab]
    keys=sorted(set(lab))
    col=[keys.index(u) for u in lab]
    tree=[(col[i],col[j]) for _,i,j in T[h:]]
    packs=[(i,j,augment(g,i,j)[0]) for _,i,j in T[:k]]
    record=[s,col,tree,packs,d]
    assert check(record)==(n,k,d)
    return record

def extremal(n,k):
    a=k+1
    q,r=divmod(n-a,a*(a-1)//2)
    pairs=list(combinations(range(a),2))
    chosen=set(pairs[:r])
    vdeg=[sum(i in e for e in chosen) for i in range(a)]
    while max(vdeg)-min(vdeg)>1:
        s=vdeg.index(max(vdeg))
        t=vdeg.index(min(vdeg))
        for j in range(a):
            e=tuple(sorted((s,j)))
            f=tuple(sorted((t,j)))
            if j!=t and e in chosen and f not in chosen:
                chosen.remove(e)
                chosen.add(f)
                vdeg[s]-=1
                vdeg[t]+=1
                break
        else:raise AssertionError
    g=[set() for i in range(n)]
    def edge(i,j):
        g[i].add(j)
        g[j].add(i)
    for x,y in pairs:edge(x,y)
    for v,(x,y) in enumerate(q*pairs+sorted(chosen),a):
        edge(v,x)
        edge(v,y)
    return g

def main():
    root=Path(__file__).resolve().parent
    records=(root/'exceptions.g6').read_text().splitlines()
    freq=Counter()
    with (root/'proofs.jsonl.gz').open('wb') as f:
        with gzip.GzipFile(fileobj=f,mode='wb',mtime=0) as z:
            for s in records:
                r=certify(s)
                z.write((json.dumps(r,separators=(',',':'))+'\n').encode('ascii'))
                freq[len(r[1])]+=1
    print('certificates by order',dict(sorted(freq.items())))
    total=0
    for n in range(2,27):
        best=-1
        for k in range(1,n):
            g=extremal(n,k)
            w=[c for c,_,_ in gomory_hu(g)]
            x=deficit(w,k)
            assert x==(n-1-k)*(k-1)//(k+1)
            best=max(best,x)
            total+=1
        assert best==n+2-(isqrt(8*n-1)+1)
    print('sharp for all',total,'pairs (n,k), n=2..26')
if __name__=='__main__':
    main()

"""Verify the path-and-partition obstruction without min-cut or graph libraries."""
from pathlib import Path
from itertools import combinations
import gzip
import json

def graph6(s):
    n=ord(s[0])-63
    assert 2<=n<=62 and len(s)==1+(n*(n-1)//2+5)//6
    bits=''.join(f'{ord(c)-63:06b}' for c in s[1:])
    g=[set() for _ in range(n)]
    for j in range(n):
        for i in range(j):
            if bits[j*(j-1)//2+i]=='1':
                g[i].add(j)
                g[j].add(i)
    return g

def undirected(i,j):
    return (i,j) if i<j else (j,i)

def check(record):
    s,col,tree,packs,claim=record
    g=graph6(s)
    n=len(g)
    seen={0}
    for _ in range(n):
        seen.update(set().union(*(g[i] for i in seen)))
    assert len(seen)==n
    t=len(tree)+1
    assert len(col)==n and set(col)==set(range(t))
    d=[[0 if i==j else t for i in range(t)] for j in range(t)]
    for a,b in tree:
        assert a in range(t) and b in range(t) and a!=b
        d[a][b]=d[b][a]=1
    for z in range(t):
        for i in range(t):
            for j in range(t):
                d[i][j]=min(d[i][j],d[i][z]+d[z][j])
    assert max(map(max,d))<t  # t-1 tree edges and connected
    cost=sum(d[col[i]][col[j]] for i,j in combinations(range(n),2) if j in g[i])
    c=list(range(n))
    total=0
    for a,b,paths in packs:
        assert a in range(n) and b in range(n) and col[a]==col[b] and c[a]!=c[b]
        c=[c[b] if u==c[a] else u for u in c]   # forest
        used=set()
        for p in paths:
            assert p[0]==a and p[-1]==b and len(set(p))==len(p)
            for x,y in zip(p,p[1:]):
                e=undirected(x,y)
                assert y in g[x] and e not in used
                used.add(e)
        total+=len(paths)
    k=len(packs)
    assert 1<=k<=n-t and total-k*(n-t)-cost+t-1==claim>0
    return n,k,claim

def main():
    root=Path(__file__).resolve().parent
    from collections import Counter
    rows=Counter()
    checked=set()
    with gzip.open(root/'proofs.jsonl.gz','rt',encoding='ascii') as f:
        for line in f:
            r=json.loads(line)
            assert r[0] not in checked
            checked.add(r[0])
            rows[check(r)]+=1
    assert checked==set((root/'exceptions.g6').read_text().splitlines())
    print('verified',len(checked),'distinct graph6 records')
    print('order  k  defect  count')
    for (n,k,d),x in sorted(rows.items()):print(f'{n:5d}{k:3d}{d:8d}{x:7d}')
if __name__=='__main__':
    main()

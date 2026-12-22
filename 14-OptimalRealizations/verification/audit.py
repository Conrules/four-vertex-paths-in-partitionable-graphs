"""Exhaustive graphic-degree audit. By default n=3..10. Python >=3.10."""
from itertools import combinations_with_replacement as multisets
from functools import lru_cache
import argparse
import optimal
from pathlib import Path

def graphic_by_reduction(a):
    d=sorted(a,reverse=True)
    while d and d[0]:
        x=d.pop(0)
        if x>len(d):return False
        for i in range(x):
            d[i]-=1
            if d[i]<0:return False
        d.sort(reverse=True)
    return True

def allcuts(g):
    n=len(g)
    deg=list(map(len,g))
    masks=[sum(1<<v for v in q) for q in g]
    for i,q in enumerate(g):
        assert i not in q and all(i in g[j] for j in q)
    D=max(deg)
    A=sum(1<<i for i,d in enumerate(deg) if d==D)
    B=sum(1<<i for i,d in enumerate(deg) if d==D-1)
    full=(1<<n)-1
    b=[0]*(1<<n)
    h=[0]*(1<<n)
    for s in range(1,1<<n):
        t=s&(s-1)
        i=(s-t).bit_length()-1
        b[s]=b[t]+deg[i]-2*(masks[i]&t).bit_count()
        h[s]=max(h[t],deg[i])
    for s in range(1,1<<(n-1)):
        t=full-s
        assert b[s]>=min(h[s],h[t]),(g,s,b[s])
        if B.bit_count()>=2 and ((not A&s and not B&t) or (not A&t and not B&s)):
            assert b[s]>=D,(g,s,'secondary invariant')

def graph6(g):
    n=len(g)
    bits=''.join('1' if j in g[i] else '0' for j in range(n) for i in range(j))
    bits+='0'*(-len(bits)%6)
    return chr(n+63)+''.join(chr(63+int(bits[i:i+6],2)) for i in range(0,len(bits),6))

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--max',type=int,default=10)
    parser.add_argument('--write',type=Path,help='write graph6 for the independent C99 audit instead of checking cuts in Python')
    args=parser.parse_args()
    optimal._build=lru_cache(maxsize=60000)(optimal._build)
    out=args.write.open('w',encoding='ascii') if args.write else None
    total=0
    for n in range(3,args.max+1):
        count=0
        for a in multisets(range(2,n),n):
            if not graphic_by_reduction(a):continue
            g=optimal.realize(a)
            assert sorted(map(len,g))==list(a)
            if out:out.write(graph6(g)+'\n')
            else:allcuts(g)
            count+=1
        total+=count
        print('order',n,'graphic',count,'cumulative',total,flush=True)
    if out:out.close()
if __name__=='__main__':
    main()

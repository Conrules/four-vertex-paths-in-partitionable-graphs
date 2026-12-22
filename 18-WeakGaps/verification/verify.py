"""Exact arithmetic, a concrete pair of partitions, and layout tests.
No randomness enters the proof checks. The example below is at t=1.
"""
from itertools import combinations,permutations
from math import comb
from collections import Counter
from fractions import Fraction


def arithmetic():
    for t,bound in enumerate((59,15,4,1),1):
        v=Fraction(comb(48*t,2*t)*2**(32*t),comb(46*t,23*t))
        assert v<Fraction(bound,100)
        print('t =',t,'R =',v,'<',str(bound)+'/100')
    assert 3*72**2<2**14 and 46*5+1<3**5
    for t in range(1,101):
        assert comb(48*t,2*t)*2**(32*t)<comb(46*t,23*t)
    for t in range(1,10001):
        assert (2*t+6)//6-1==t//3
        r=t//2
        assert 2*(23*t+r+t-r)==48*t
        if t>=20:assert 8*(r+1)*(t-r-5)>=t*t//2
    print('Checked 100 integer estimates, 10000 rounding and arc-length tests.')


def partitions():
    # Both partitions are indexed by residue classes modulo 16.
    P=[(3*i,3*i+1,3*i+2) for i in range(16)]
    Q=[(3*i,3*((i+1)%16)+1,3*((i+5)%16)+2) for i in range(16)]
    V=set(range(48))
    for L in (P,Q):assert sorted(x for T in L for x in T)==list(range(48))
    T=P+Q
    A={x:set() for x in V}
    for g in T:
        for x,y in permutations(g,2):A[x].add(y)
    # For a pair of disjoint 23-sets the two omitted points determine Z.
    # If nothing is mixed, A is a union of connected components after removing Z.
    counts=Counter()
    for z in combinations(V,2):
        todo=V-set(z)
        sizes=[]
        while todo:
            root=todo.pop()
            frontier=[root]
            size=0
            while frontier:
                x=frontier.pop()
                size+=1
                nxt=A[x]&todo
                todo-=nxt
                frontier.extend(nxt)
            sizes.append(size)
        choices={0}
        for k in sizes:choices|={s+k for s in choices}
        assert 23 not in choices
        counts[tuple(sorted(sizes))]+=1
    assert sum(counts.values())==1128
    print('Component counts for every choice of the two omitted points:',dict(counts))
    E=[(x,48) for x in V]+[(x,49+i) for i,g in enumerate(T) for x in g]
    degree=Counter(x for e in E for x in e)
    assert len(E)==len(set(E))==144 and all(x<48<=y for x,y in E)
    assert sorted(degree.values())==[3]*80+[48] and degree[48]==48
    print('Explicit example: 81 vertices, 144 edges, 80 vertices of degree three.')
    for a in range(1,48,2):
        if a%3==0:continue
        for b in range(48):
            pos={x:1+(a*x+b)%48 for x in V}
            col={(x,y):pos[x]+(0 if y==48 else 1 if y<65 else 2) for x,y in E}
            span=max(abs(pos[x]-pos[y]) for x in V for y in A[x])
            assert span>=3
            w=0
            for i in degree:
                colors=sorted(v for e,v in col.items() if i in e)
                assert len(set(colors))==degree[i]
                if i!=48:w=max(w,max(y-x-1 for x,y in zip(colors,colors[1:])))
            assert span<=6*(w+1) and w+1<=span
    print('Checked both inequalities on 768 layouts.')
    for n in range(3,1001):
        increments=([1] if n%2==0 else [2,-1])+[1,-1]*((n-2)//2)
        assert sum(increments)==1 and len(increments)==n-1
        assert all(1<=abs(s)<=2 for s in increments)
    print('Checked cycles of every length from 3 to 1000.')


if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    arithmetic()
    partitions()
    print('PASS')

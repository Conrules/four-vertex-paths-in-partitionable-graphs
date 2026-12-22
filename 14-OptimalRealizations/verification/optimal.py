"""Construct optimal realizations of degree and cut sequences.

Input sequences need not be sorted. Graphs use zero-based vertices and
adjacency lists of sets. Vertex indices are not tied to input positions.
Python 3.10+ standard library. Optional audit memoization is outside the API.
"""
from itertools import combinations
from collections import Counter,deque

def graphical(d):
    """Classical Erdos-Gallai test, including parity."""
    a=sorted(d,reverse=True)
    return (all(type(x) is int and 0<=x<len(a) for x in a) and sum(a)%2==0 and
            all(sum(a[:k])<=k*(k-1)+sum(min(k,x) for x in a[k:])
                for k in range(1,len(a)+1)))

def groupcut(g,A,B):
    """Minimum undirected cut separating the two nonempty terminal sets."""
    A=set(A)
    B=set(B)
    assert A and B and not A&B
    f=0
    used=set()
    while True:
        parent={i:None for i in A}
        todo=deque(sorted(A))
        dest=None
        while todo and dest is None:
            i=todo.popleft()
            for j in g[i]:
                if j in parent or (i,j) in used:continue
                parent[j]=i
                todo.append(j)
                if j in B:
                    dest=j
                    break
        if dest is None:
            s=set(parent)
            assert sum(len(g[i]-s) for i in s)==f
            return f
        j=dest
        while j not in A:
            i=parent[j]
            if (j,i) in used:used.remove((j,i))
            else:used.add((i,j))
            j=i
        f+=1

def add(g,i,j):
    assert i!=j and j not in g[i]
    g[i].add(j)
    g[j].add(i)

def make_cycle(g,vs):
    assert len(vs)>=3
    for u,v in zip(vs,vs[1:]+vs[:1]):add(g,u,v)

def extend_set(keep,avoid,L,size):
    keep=set(keep)
    avoid=set(avoid)
    assert keep.isdisjoint(avoid) and len(keep)<=size
    keep.update(sorted(set(L)-keep-avoid)[:size-len(keep)])
    assert len(keep)==size
    return keep

def two_by_two(g,L,k):
    """A two-versus-two placement that requires more than k edges."""
    a,b,c,d=sorted(L)[:4]
    for u,v,w in ((b,c,d),(c,b,d),(d,b,c)):
        if groupcut(g,{a,u},{v,w})>k:
            return {a,u},{v,w}
    raise AssertionError("three incompatible minimum cuts")

def spread_pair(g,A,L,k):
    for i,j in combinations(sorted(L),2):
        if groupcut(g,A,{i,j})>k:
            return {i,j}
    raise AssertionError("no pair witnesses terminal-set separation")

def promote(g,A,L,k,m):
    """Choose m vertices from L of degree k to join the old (k+1)-vertices A."""
    A,L=set(A),set(L)
    assert A and m>=2 and len(L)>=m
    if m==len(L):return L
    pq=spread_pair(g,A,L,k)
    if len(L)-m<2:return extend_set(pq,(),L,m)
    # Find a matching of size two in the graph of pairs of different classes.
    p,q=sorted(pq)
    rem=sorted(L-pq)
    for i,j in combinations(rem,2):
        if groupcut(g,A,{i,j})>k:
            return extend_set(pq,{i,j},L,m)
    # The remainder is one class. If p and q both lie outside, use two pairs.
    i,j=rem[:2]
    if groupcut(g,A,{p,i})>k and groupcut(g,A,{q,j})>k:
        return extend_set({p,i},{q,j},L,m)
    # Exactly one of p,q lies outside. Keep it and one of three in the class.
    outside=p if groupcut(g,A,{p,i})>k else q
    rest=sorted(L-{outside})
    for x in rest[:3]:
        others=set(rest[:3])-{x}
        if groupcut(g,{outside,x},others)>k:
            return extend_set({outside,x},others,L,m)
    raise AssertionError("the four-terminal lemma failed")

def _build(a):
    """a is a decreasing graphic tuple of minimum at least two."""
    n=len(a)
    D,m=a[0],a[-1]
    if D==2:
        g=[set() for i in a]
        make_cycle(g,list(range(n)))
        return tuple(map(frozenset,g))
    if a[1]==2:
        # The only non-2 degree is even. Form D/2 cycles at the hub.
        assert D%2==0 and n-1>=D
        g=[set() for i in a]
        for i in range(1,D-1,2):
            make_cycle(g,[0,i,i+1])
        make_cycle(g,[0]+list(range(D-1,n)))
        return tuple(map(frozenset,g))
    rem=a[:-1]
    r=rem.count(D)
    s=rem.count(D-1)
    b=tuple(sorted([d-int(i<m) for i,d in enumerate(rem)],reverse=True))
    g=[set(v) for v in _build(b)]
    bins={}
    for i,v in enumerate(g):
        bins.setdefault(len(v),set()).add(i)
    need=Counter(x-1 for x in rem[:m])
    take={j:set(sorted(bins[j])[:cnt]) for j,cnt in need.items()}
    if r>m:
        take[D-1]=promote(g,bins[D],bins[D-1],D-1,m)
    elif r==m and s>=2:
        keep,avoid=two_by_two(g,bins[D-1],D-1)
        take[D-1]=extend_set(keep,avoid,bins[D-1],r)
    elif r==1 and s>=2 and r+s<=m:
        p=spread_pair(g,bins[D-1],bins[D-2],D-2)
        take[D-2]=extend_set(p,(),bins[D-2],s)
    neighbours=set().union(*take.values())
    assert len(neighbours)==m
    g.append(set())
    for v in neighbours:add(g,v,n-1)
    assert sorted(map(len,g),reverse=True)==list(a)
    return tuple(map(frozenset,g))

def realize(d):
    """A simple optimal realization of a graphic degree list of minimum >=2."""
    a=tuple(sorted(d,reverse=True))
    if not a or a[-1]<2 or not graphical(a):
        raise ValueError('a graphic list with all degrees at least 2 is required')
    return [set(v) for v in _build(a)]

def augmented(c):
    """Return the normalized degree list or None. Ignore bridge entries here."""
    if not all(type(x) is int and x>=1 for x in c):return None
    a=sorted((x for x in c if x!=1),reverse=True)
    if not a:return []
    d=[a[0]+sum(a[1:])%2]+a
    return d if graphical(d) else None

def from_cuts(c):
    """A connected realization of the prescribed positive cut sequence, or None."""
    c=list(c)
    a=augmented(c)
    if a is None:return None
    g=realize(a) if a else [set()]
    for _ in range(c.count(1)):
        g.append(set())
        add(g,0,len(g)-1)
    return g

if __name__=='__main__':
    import sys
    if len(sys.argv)<2 or sys.argv[1] not in ('degree','cuts'):
        print("Usage: python optimal.py degree 5 5 3 3 2 2")
        print("   or: python optimal.py cuts 4 4 2 2 2")
        raise SystemExit(0)
    values=list(map(int,sys.argv[2:]))
    g=(realize if sys.argv[1]=='degree' else from_cuts)(values)
    if g is None:print('No such connected simple graph')
    else:
        print('Order',len(g))
        for i,neigh in enumerate(g):print(i,sorted(neigh))

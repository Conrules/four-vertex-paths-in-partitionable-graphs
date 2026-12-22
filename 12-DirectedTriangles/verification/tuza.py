"""Tuza's H2 and H3. Construct roots and find explicit odd obstructions.
Uses only Python 3.10+ standard library. Calls are documented in README.md.
Graphs are finite simple. A digraph may contain antiparallel arcs.
"""
from itertools import combinations, permutations, product
from collections import defaultdict
import json
import sys


def sides(x, y, z, kind):
    return (x, y), (y, z), ((x, z) if kind == 'T' else (z, x))


def triangles(n, arcs, kind):
    """Selected three-arc sets. An ordered triple in T is in source-to-sink order."""
    assert kind in ('T', 'C')
    A=set(map(tuple,arcs))
    assert all(0<=x<n and 0<=y<n and x!=y for x,y in A)
    for x,y,z in permutations(range(n),3):
        if kind=='C' and x!=min(x,y,z):
            continue
        t=frozenset(sides(x,y,z,kind))
        if t<=A:
            yield t


def forward(n, arcs, kind):
    T=list(triangles(n,arcs,kind))
    E={(i,j) for i,j in combinations(range(len(T)),2) if T[i]&T[j]}
    return T,E


def valid_ring(n, arcs, kind, cert):
    A=set(map(tuple,arcs))
    V=list(map(tuple,cert['junctions']))
    B=list(map(tuple,cert['labels']))
    m=len(V)
    T=set(triangles(n,A,kind))
    if len(B)!=m or m<5 or m%2==0 or len(set(V))!=m or set(V)&set(B):
        return False
    if any(frozenset((V[i],V[(i+1)%m],B[i])) not in T for i in range(m)):
        return False
    return all(B[i]!=B[j] or j-i in (1,m-1) for i,j in combinations(range(m),2))


def obstruction(n, arcs, kind):
    """Find an odd ring in the labeled graph on arcs, or None when perfect.
    Depth-first certificate search can be exponential.
    """
    A=set(map(tuple,arcs))
    adj=defaultdict(list)
    for t in triangles(n,A,kind):
        for a,b,c in permutations(t):
            adj[a].append((b,c))
    for x in sorted(adj):
        adj[x].sort()
    def grow(first,V,B):
        a=V[-1]
        for b,c in adj[a]:
            if b<first or b in B or c in V:
                continue
            if b==first:
                if len(V)>=5 and len(V)%2 and V[1]<V[-1] and c not in B[1:-1]:
                    answer={'junctions':V,'labels':B+[c]}
                    assert valid_ring(n,A,kind,answer)
                    return answer
            elif b not in V and c not in B[:-1]:
                found=grow(first,V+[b],B+[c])
                if found is not None:
                    return found
    for a in sorted(adj):
        witness=grow(a,[a],[])
        if witness is not None:
            return witness
    return None


def sorted_pair(i,j):
    return (min(i,j),max(i,j))


def undir(n,edges):
    E={sorted_pair(x,y) for x,y in edges}
    assert all(0<=x<y<n for x,y in E)
    N=[set() for _ in range(n)]
    for x,y in E:
        N[x].add(y)
        N[y].add(x)
    return E,N


def is_clique(t,N):
    return all(v in N[u] for u,v in combinations(t,2))


def fixed_cover(n,E,N):
    """In the cyclic case each edge is in exactly one maximal clique."""
    blocks=set()
    for u,v in E:
        t=frozenset({u,v}|(N[u]&N[v]))
        if not is_clique(t,N):
            return None
        blocks.add(t)
    if any(sum(i in t for t in blocks)>3 for i in range(n)):
        return None
    return sorted(tuple(sorted(t)) for t in blocks)


def transitive_covers(n,E,N,oriented):
    """Enumerate multiset covers, including redundant copies of small cliques.
    Once large cliques have been forced, all remaining choices are bounded in size.
    """
    threshold=5 if oriented else 7
    cap=1 if oriented else 2
    forced=set()
    for s in combinations(range(n),threshold):
        if not is_clique(s,N):
            continue
        x=set(s)|set.intersection(*(N[v] for v in s))
        if not is_clique(x,N):
            return
        forced.add(tuple(sorted(x)))
    if len(forced)>3*n:
        return
    freq=[0]*n
    hits={e:0 for e in E}
    def delta(t,amount):
        for v in t:
            freq[v]+=amount
        for e in combinations(t,2):
            hits[e]+=amount
    selected=sorted(forced)
    for t in selected:
        delta(t,1)
    if any(v>3 for v in freq) or any(v>cap for v in hits.values()):
        return
    small=[t for size in range(min(n,threshold-1),1,-1)
           for t in combinations(range(n),size) if is_clique(t,N)]
    def available(t):
        return all(freq[i]<3 for i in t) and all(hits[e]<cap for e in combinations(t,2))
    # First cover all edges, then allow any remaining small classes again.
    seen=set()
    def search():
        key=tuple(sorted(selected))
        if key in seen:
            return
        seen.add(key)
        missing=next((e for e in sorted(E) if not hits[e]),None)
        if missing is None:
            yield list(key)
            if oriented:
                return
        if any(freq[v]==3 for x in E if not hits[x] for v in x):
            return
        for t in small:
            if missing is not None and not set(missing).issubset(t):
                continue
            if available(t):
                delta(t,1)
                selected.append(t)
                yield from search()
                selected.pop()
                delta(t,-1)
    yield from search()


class Merge:
    def __init__(self,n):
        self.p=list(range(n))

    def find(self,x):
        while self.p[x]!=x:
            self.p[x]=self.p[self.p[x]]
            x=self.p[x]
        return x

    def impose(self,x,y):
        self.p[self.find(x)]=self.find(y)


def join_labels(L,orders,kind,oriented):
    """Form the forced equality graph on the two ends of each label."""
    def tail(i):
        return 2*i
    def head(i):
        return 2*i+1
    ds=Merge(2*L)
    for a,b,c in orders:
        ds.impose(head(a),tail(b))
        if kind=='C':
            ds.impose(head(b),tail(c))
            ds.impose(head(c),tail(a))
        else:
            ds.impose(tail(a),tail(c))
            ds.impose(head(b),head(c))
    idx={}
    def number(i):
        return idx.setdefault(ds.find(i),len(idx))
    A=[(number(2*i),number(2*i+1)) for i in range(L)]
    arcs=set(A)
    if len(arcs)!=L or any(x==y for x,y in A):
        return None
    if oriented and any((y,x) in arcs for x,y in A):
        return None
    wanted=[frozenset(A[i] for i in row) for row in orders]
    if len(set(wanted))!=len(orders):
        return None
    if set(wanted)!=set(triangles(len(idx),arcs,kind)):
        return None
    return {'n':len(idx),'arcs':A,'faces':[list(t) for t in orders]}


def realize(n,edges,kind,oriented=False):
    """Find a root of a labeled graph on 0,...,n-1, or return None."""
    E,N=undir(n,edges)
    if kind=='C':
        Q=fixed_cover(n,E,N)
        if Q is None:
            return None
        covers=[Q]
    elif kind=='T':
        covers=transitive_covers(n,E,N,oriented)
    else:
        raise ValueError('kind must be C or T')
    for cover in covers:
        if any(len(set(t).intersection(v))>2 for t,v in combinations(cover,2)):
            continue
        groups=[tuple(t) for t in cover]
        rows=[[i for i,t in enumerate(groups) if u in t] for u in range(n)]
        for v,row in enumerate(rows):
            while len(row)<3:
                row.append(len(groups))
                groups.append((v,))
        if len(set(map(tuple,rows)))<n:
            continue
        options=[]
        for row in rows:
            if kind=='C':
                choices=[tuple(row), (row[0],row[2],row[1])]
                if sum(len(groups[t])>1 for t in row)<2:
                    choices=choices[:1]
            else:
                # Private labels with the same incidence can be permuted freely.
                choices=[]
                seen=set()
                for order in permutations(row):
                    sig=tuple(groups[t] if len(groups[t])==1 else t for t in order)
                    if sig not in seen:
                        choices.append(order)
                        seen.add(sig)
            options.append(choices)
        if kind=='C':
            first=next((i for i,ch in enumerate(options) if len(ch)>1),None)
            if first is not None:
                options[first]=options[first][:1]  # global reversal
        for orders in product(*options):
            obj=join_labels(len(groups),orders,kind,oriented)
            if obj is not None:
                obj['kind']=kind
                assert verify_root(n,E,obj,oriented)
                return obj
    return None


def verify_root(n,E,obj,oriented=False):
    A=list(map(tuple,obj['arcs']))
    Q=[frozenset(A[i] for i in row) for row in obj['faces']]
    if len(A)!=len(set(A)) or any(x==y for x,y in A):
        return False
    if oriented and any((y,x) in set(A) for x,y in A):
        return False
    if len(Q)!=n or len(set(Q))!=n or set(Q)!=set(triangles(obj['n'],A,obj['kind'])):
        return False
    return {(i,j) for i,j in combinations(range(n),2) if Q[i]&Q[j]}==set(E)


if __name__=='__main__':
    if len(sys.argv)!=2:
        raise SystemExit('usage: python tuza.py input.json')
    with open(sys.argv[1],encoding='utf8') as f:
        data=json.load(f)
    mode=data.pop('mode')
    if mode=='realize':
        answer=realize(**data)
    elif mode=='perfect':
        t,E=forward(**data)
        w=obstruction(**data)
        answer={'perfect':w is None,'obstruction':w,'triangles':[sorted(x) for x in t],
                'intersection_edges':sorted(E)}
    else:
        raise ValueError('mode must be realize or perfect')
    print(json.dumps(answer,indent=2))


"""Direct test of the pentagon construction on page 2.
Imports the graph utilities in check_product.py. No third-party dependencies.
"""
from itertools import combinations
from check_product import Graph, normalize, hom, cycle, clique, odd_check

def grid():
    n=6
    idx={}
    def v(a,b):
        p=(a,b)
        if a in (0,n) or b in (0,n+1):
            p=min(p,(n-a,n+1-b))
        return idx.setdefault(p,len(idx))
    E=set()
    for a in range(n+1):
        for b in range(n+2):
            if a: E.add(tuple(sorted([v(a-1,b),v(a,b)])))
            if b: E.add(tuple(sorted([v(a,b-1),v(a,b)])))
    R=Graph(len(idx))
    for s,t in E: R.add(s,t)
    odd_check(R,5)
    assert R.connected() and not hom(R,cycle(3),[(0,0),(1,1)])
    print('Grid quotient: vertices=%d edges=%d, no closed walk of length 1, 3 or 5, no 3-colouring.'%(len(R),len(E)))

def short_x(G):
    Z=normalize(G,5)
    X=Graph(len(Z)); col=[0]*len(Z)
    for a,b in Z.pairs():
        c=X.new(); d=X.new()
        X.add(a,c); X.add(c,d); X.add(d,b)
        col.extend((1,2))
    for i in range(len(X)):
        Q=[i]+[X.new() for _ in range(4)]
        for a,b in zip(Q,Q[1:]+[i]): X.add(a,b)
        col.extend((col[i]+j)%3 for j in (1,2,1,2))
    assert len(col)==len(X) and all(col[x]!=col[y] for x,y in X.pairs())
    return X

if __name__=='__main__':
    grid()
    N=Y=0
    for n in range(1,6):
        E=list(combinations(range(n),2))
        for m in range(1<<len(E)):
            G=Graph(n)
            for j,e in enumerate(E):
                if m>>j&1: G.add(*e)
            X=short_x(G)
            # Fix the image of one edge using the transitive action on arcs.
            good=hom(X,cycle(5),[(0,0),(min(X.N[0]),1)])
            base=hom(G,clique(3),[(0,0)])
            assert good==base
            N+=1; Y+=good
    print('Expanded pentagon construction: %d agree (%d positive, %d negative).'%(N,Y,N-Y))


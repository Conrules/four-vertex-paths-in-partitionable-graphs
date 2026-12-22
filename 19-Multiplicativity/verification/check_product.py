"""Deterministic checks for the reduction in Multiplicativity.pdf.
Python 3.10+, standard library only. No graph library is used.
"""
from itertools import combinations
from collections import deque, Counter

class Graph:
    def __init__(self,n=0):
        self.N=[set() for _ in range(n)]
    def __len__(self):
        return len(self.N)
    def new(self):
        self.N.append(set())
        return len(self)-1
    def add(self,u,v):
        assert u!=v and v not in self.N[u]
        self.N[u].add(v)
        self.N[v].add(u)
    def pairs(self):
        return [(v,w) for v,a in enumerate(self.N) for w in a if v<w]
    def delta(self):
        return max(map(len,self.N))
    def connected(self):
        Q=[0]; S=set(Q)
        for v in Q:
            for w in self.N[v]-S:
                S.add(w); Q.append(w)
        return len(S)==len(self)

def cycle(g):
    a=Graph(g)
    for i in range(g):
        a.add(i,(i+1)%g)
    return a

def clique(n):
    a=Graph(n)
    for e in combinations(range(n),2):
        a.add(*e)
    return a

def hom(A,B,initial=None):
    """Independent binary constraint solver with arc consistency and branching."""
    all_bits=(1<<len(B))-1
    N=[sum(1<<t for t in S) for S in B.N]
    D=[all_bits]*len(A)
    if initial:
        for v,c in initial:
            D[v]=1<<c
    cache={}
    def image(mask):
        if mask in cache: return cache[mask]
        n=mask; U=0
        while n:
            b=n&-n; n-=b
            U|=N[b.bit_length()-1]
        cache[mask]=U
        return U
    def search(D,Q):
        while Q:
            i=Q.pop()
            U=image(D[i])
            for j in A.N[i]:
                V=D[j]&U
                if not V: return None
                if V!=D[j]:
                    D[j]=V; Q.append(j)
        x=min((j for j,v in enumerate(D) if v&(v-1)),
              key=lambda i:(D[i].bit_count(),-len(A.N[i])),default=None)
        if x is None: return [v.bit_length()-1 for v in D]
        n=D[x]
        while n:
            b=n&-n; n-=b
            T=D[:]; T[x]=b
            ans=search(T,[x])
            if ans is not None: return ans
        return None
    sol=search(D,list(range(len(A))))
    if sol is not None:
        assert all(sol[v] in B.N[sol[w]] for v,w in A.pairs())
    return sol is not None

def normalize(G,g):
    """Bridge components, add one edge if needed and join a clique of size g-3."""
    n=len(G)
    H=Graph(max(n,2))
    for e in G.pairs(): H.add(*e)
    S=set(range(len(H))); prev=None
    while S:
        start=min(S)
        if prev is not None: H.add(prev,start)
        Q=[start]; S.remove(start)
        for v in Q:
            for w in H.N[v]&S:
                S.remove(w); Q.append(w)
        prev=start
    for _ in range(g-3):
        t=H.new()
        for i in range(t): H.add(t,i)
    return H


def odd_check(F,g):
    for i in range(len(F)):
        S={i}
        for ell in range(1,g+1):
            S=set().union(*(F.N[j] for j in S))
            if ell%2: assert i not in S

def lengths(A,v):
    Q=[v]; d={v:0}
    for x in Q:
        for y in A.N[x]:
            if y not in d:
                d[y]=d[x]+1; Q.append(y)
    assert len(d)==len(A)
    return d

def witness(g):
    """Check the face-boundary certificate in the free abelian group on edges."""
    m=g+1; n=m+1
    def get(i,j):
        a=(i,j)
        if i in (0,m) or j in (0,n): a=min(a,(m-i,n-j))
        return idx.setdefault(a,len(idx))
    idx={}; P=[[get(i,j) for j in range(n+1)] for i in range(m+1)]
    R=Graph(len(idx)); axes={}; squares=[]
    for i in range(m):
        for j in range(n):
            S=[P[i][j],P[i+1][j],P[i+1][j+1],P[i][j+1]]
            assert len(set(S))==4
            squares.append(S)
            for a,(u,v) in enumerate(zip(S,S[1:]+S[:1])):
                if v not in R.N[u]: R.add(u,v)
                assert axes.setdefault((u,v),a%2)==a%2
                assert axes.setdefault((v,u),a%2)==a%2
    assert R.connected() and len(R)==m*m+m+1
    assert Counter(map(len,R.N))=={2:2,4:len(R)-2}
    slots={}
    if g>3:
        F=Graph(4*len(R))
        for u,nb in enumerate(R.N):
            for j in range(4): F.add(4*u+j,4*u+(j+1)%4)
            for a in (0,1):
                row=sorted(v for v in nb if axes[u,v]==a)
                assert 1<=len(row)<=2
                for k,v in enumerate(row): slots[u,v]=4*u+a+2*k
        for u,v in R.pairs(): F.add(slots[u,v],slots[v,u])
    else:
        F=R
        slots={(u,v):u for u in range(len(R)) for v in R.N[u]}
    assert F.connected() and F.delta()==(3 if g>=5 else 4)
    odd_check(F,g)
    total=Counter()
    for S in squares:
        lifted=[]
        for i,u in enumerate(S):
            v=S[(i+1)%4]
            total[min(u,v),max(u,v)]+=1 if u<v else -1
            if g>=5: lifted.append(slots[u,S[i-1]])
            lifted.append(slots[u,v])
        assert len(lifted)<2*g and len(lifted)%2==0
        assert all(v in F.N[u] for u,v in zip(lifted,lifted[1:]+lifted[:1]))
    half=P[0][:1]+[P[i][0] for i in range(1,m+1)]+P[m][1:]
    assert half[-1]==half[0] and (len(half)-1)%2
    for u,v in zip(half,half[1:]): total[min(u,v),max(u,v)]-=2 if u<v else -2
    assert not any(total.values())
    return F,max(max(lengths(F,i).values()) for i in range(len(F)))

def make_h(g,F):
    H=Graph(len(F)+g)
    for u,v in F.pairs(): H.add(u+g,v+g)
    for i in range(g): H.add(i,(i+1)%g)
    H.add(0,g+next(i for i,T in enumerate(F.N) if len(T)==2))
    return H

def regularize(A,d,colors=None):
    assert A.connected() and A.delta()<=d
    while min(map(len,A.N))<d:
        B=Graph(2*len(A))
        for u,v in A.pairs():
            B.add(u,v); B.add(u+len(A),v+len(A))
        for i,S in enumerate(A.N):
            if len(S)<d: B.add(i,i+len(A))
        if colors is not None:
            k=max(colors)+1
            colors=colors+[(x+1)%k for x in colors]
        A=B
    assert A.connected() and set(map(len,A.N))=={d}
    if colors is not None:
        assert all(colors[i]!=colors[j] for i,j in A.pairs())
    return A,colors

def make_x(G,g,diameter):
    Z=normalize(G,g)
    X=Graph(); colors=[]; seen=set(); variables=[]; first=None
    def vertex(c):
        colors.append(c)
        return X.new()
    def path(P):
        for u,v in zip(P,P[1:]): X.add(u,v)
    def mark(P):
        assert len(P)==len(set(P))==g
        assert all(v in X.N[u] for u,v in zip(P,P[1:]+P[:1]))
        seen.update(P)
    def eq(S):
        a=vertex(2); b=vertex(3); X.add(a,b)
        for t in S:
            X.add(a,t); X.add(b,t); mark([a,b,t])
    def triangles(d):
        L=[vertex(0) for _ in range(d)]; D=deque(L)
        while len(D)>3:
            w=vertex(0)
            eq([D.popleft(),D.popleft(),w]); D.appendleft(w)
        eq(list(D))
        ends=[]
        for t in L:
            for _ in range(diameter+1):
                w=vertex(0); eq([t,w]); t=w
            ends.append(t)
        return ends
    def chain(d):
        ends=[]; prev=None
        for i in range(1+(d-1)*(diameter+2)):
            start=1 if i%2 else 3
            S=[None]*g
            if prev is not None:
                S[start:start+2]=prev[start:start+2]
            for j in range(g):
                if S[j] is None: S[j]=vertex(0 if not j else 1+(j-1)%2)
            for j in range(g):
                if prev is None or j!=start: X.add(S[j],S[(j+1)%g])
            mark(S)
            if i%(diameter+2)==0: ends.append(S[0])
            prev=S
        return ends
    for N in Z.N:
        L=triangles(len(N)) if g==3 else chain(len(N))
        for x in L:
            D=lengths_local(X,x,diameter)
            assert all(z not in D for z in L if z!=x)
        variables.append(L)
    for u,v in Z.pairs():
        a=variables[u].pop(); b=variables[v].pop()
        if first is None: first=(a,b)
        if g==3:
            colors[b]=1; X.add(a,b)
        else:
            mid=[vertex(1+j%2) for j in range(g-3)]
            path([a]+mid+[b])
            for x,y in zip(mid[::2],mid[1::2]):
                extra=[vertex(0 if j%2==0 else 1) for j in range(g-2)]
                path([y]+extra+[x]); mark([x,y]+extra)
    assert all(not S for S in variables)
    assert X.connected() and X.delta()==(4 if g==3 else 3)
    assert seen==set(range(len(X))) and min(map(len,X.N))>=2
    assert all(colors[u]!=colors[v] for u,v in X.pairs())
    return X,colors

def lengths_local(A,s,r):
    Q=[s]; D={s:0}
    for u in Q:
        if D[u]<r:
            for v in A.N[u]:
                if v not in D:
                    D[v]=D[u]+1; Q.append(v)
    return D

def count_test():
    # Exhaustively solve the two small state spaces independently.
    for g in (3,5,7):
        F,d=witness(g)
        b=4 if g==3 else 3
        H,_=regularize(make_h(g,F),b)
        odd_check(H,g-2)
        print('g=%d F=%d diam=%d regular_H=%d degree=%d'%(g,len(F),d,len(H),H.delta()))
        # Validate the relations used by the reduction.
        C=cycle(g)
        walks={0}
        for _ in range(g-2): walks=set().union(*(C.N[i] for i in walks))
        assert walks==set(range(1,g))
        if g>=5:
            for i in range(2,g):
                for j in range(g):
                    assert hom(C,C,[(0,0),(1,1),(i,j)])==(i==j)
        for G in (clique(3),clique(4)):
            X,col=make_x(G,g,d)
            Y,ret=regularize(X,b,col)
            print('  K%d X=%d regular_X=%d product=%d degree=%d supplied=%d'%(
                len(G),len(X),len(Y),len(Y)*len(H),H.delta()*Y.delta(),1+max(ret)))
        cnt=[0,0]
        for n in range(1,6):
            edges=list(combinations(range(n),2))
            for bits in range(1<<len(edges)):
                G=Graph(n)
                for j,(v,w) in enumerate(edges):
                    if bits>>j&1: G.add(v,w)
                target=hom(G,clique(3),[(0,0)])
                # Evaluate the terminal constraint problem on Z, without
                # creating the long intervening rings of equivalent pins.
                Z=normalize(G,g)
                assert hom(Z,clique(g),[(0,0)])==target
                cnt[int(target)]+=1
        print('  labelled <=5: no=%d yes=%d'%tuple(cnt))

if __name__=="__main__": count_test()


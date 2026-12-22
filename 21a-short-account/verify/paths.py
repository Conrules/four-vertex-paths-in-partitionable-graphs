"""Finite regression for the exact visits, path identities and powers in Section 29.
Synthetic centre incidence data test the local identities. No feasibility is assumed.
"""
from fractions import Fraction as F
from random import Random
from itertools import product

if not __debug__:
    raise RuntimeError('Run with assertions enabled')


def sample(n,seed,reverse):
    """Vertices (A_0,F_1,A_1,...,F_n,A_n), extra single centres P_0,...,P_n.
    A double centre visits every later vertex of parity opposite its left endpoint.
    In the reversed case reverse this rule. Each single centre visits every F.
    """
    r=Random(seed)
    path=range(2*n+1)
    P=lambda i: 2*n+1+i
    name=lambda x: ('P',x-P(0)) if x>P(0)-1 else (('F',(x+1)//2) if x%2 else ('A',x//2))
    def colour(x):
        s,a=name(x)
        return ('P' if s=='A' else s,a)
    roles={('u',i):{P(i)} for i in range(n+1)}
    roles.update({('e',i):{i,i+1} for i in range(2*n)})
    visits={('u',i):{P(i)}|set(range(1,2*n,2)) for i in range(n+1)}
    for i in range(n+1):
        for j in range(i):
            x,y=(i,j) if r.randrange(2) else (j,i)
            visits['u',x].add(P(y))
    for i in range(2*n):
        rest=(set(range(i-2,-1,-2)) if reverse else set(range(i+3,2*n+1,2)))
        visits['e',i]={i,i+1}|rest
    for i in roles:
        assert roles[i]<=visits[i]
        assert len({colour(z) for z in visits[i]})==len(visits[i])
        for j in roles:
            c=len(roles[i]&visits[j])+len(roles[j]&visits[i])-len(roles[i]&roles[j])
            assert c==1+(i==j and i[0]=='e'), (i,j,c)
    def hole(i,a):
        return int(P(a) not in visits[i] and 2*a not in visits[i])
    hits={}
    total=0
    segments=0
    for b in range(1,n+1):
        for a in range(b):
            # Sum the incidence differences explicitly.
            d={}
            for i in range(a,b):
                for x,s in ((('u',i),1),(('e',2*i),1),(('u',i+1),-1),(('e',2*i+1),-1)):
                    d[x]=d.get(x,0)+s
            d={x:z for x,z in d.items() if z}
            assert sum(d.values())==0 and len(d)==2*(b-a)+2
            comp={c:sum(z for x,z in d.items() if c in roles[x]) for c in range(3*n+2)}
            assert {c:z for c,z in comp.items() if z}=={P(a):1,2*a:1,P(b):-1,2*b:-1}
            assert sum(z*(hole(x,b)-hole(x,a)) for x,z in d.items())==b-a+2
            rows=0
            for j in range(2*a,2*b):
                for k in (a,b):
                    if hole(('e',j),k):
                        rows+=1
                        hits[j,k]=hits.get((j,k),0)+1
            assert rows>=b-a
            total+=rows
            segments+=1
    assert total>=n*(n+1)*(n+2)//6
    assert max(hits.values())<=2*n
    assert 12*len(hits)>=(n+1)*(n+2)
    return segments


def disjoint_primary(seed):
    """Check the primary/extra split against rational random label data."""
    r=Random(seed)
    n,g,k=22,7,16
    sets=[{j for j in range(k) if r.randrange(4)==0} for _ in range(n)]
    z=[F(r.randrange(1,5),80) for _ in range(n)]
    b=[[F(r.randrange(6),5000) for _ in range(k)] for _ in range(g)]
    alpha=max(sum(x) for x in zip(*b))
    groups=[{j for j in range(n) if r.randrange(3)==0} for _ in range(g)]
    pairs={(x,y):sorted(sets[x]&sets[y]) for x,y in product(range(n),repeat=2)}
    rep=sum(z[x]*z[y]*max(0,len(lab)-1) for (x,y),lab in pairs.items())
    extras=F(0)
    for i,T in enumerate(groups):
        first=[F(0)]*k
        more=[F(0)]*k
        for x,y in product(T,repeat=2):
            for j,B in enumerate(pairs[x,y]):
                (more if j else first)[B]+=z[x]*z[y]
        for j in range(k):
            assert first[j]+more[j]==sum(z[x] for x in T if j in sets[x])**2
        lhs=sum(p*f for p,f in zip(b[i],first))
        assert lhs**2<=sum(v*v for v in b[i])*sum(z[x] for x in T)**2
        extras+=sum(p*f for p,f in zip(b[i],more))
    assert extras<=alpha*rep


def exponents(q,e,alpha,high,cutoff,target):
    # Exponents are measured in powers of K. The small-o gains come from E and alpha.
    M=e-high
    J=e-cutoff
    assert e-alpha==q
    assert F(e,2)+max(J,F(e,2))==target
    assert alpha+q+high==target
    assert alpha+e+cutoff==target
    assert alpha+F(e,2)+max(M,F(e+cutoff,2))==target


if __name__=='__main__':
    assert 10*F(1,1000)+400*F(1,1000)**2<1
    exponents(11,10,-1,2,3,12)
    print('Powers and rounding constants OK')
    lengths=list(range(1,22))+[24,32,40]
    print('Path segments',sum(sample(n,s,rev) for n,s,rev in product(lengths,range(3),(0,1))))
    for s in range(100):
        disjoint_primary(s)
    print('Primary/extra splits',100)

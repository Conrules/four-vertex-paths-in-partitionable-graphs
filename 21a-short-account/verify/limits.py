"""Rational checks for the stability and projection calculations.
No external dependencies. These finite regressions do not prove any limit.
"""
from fractions import Fraction as F
from itertools import product
from random import Random

def dot(u,v):
    return sum(a*b for a,b in zip(u,v))

def limits():
    assert F(3,8)-F(8,5)/7<F(16,100)
    assert F(7,10)*F(8,5)*F(17,100)>F(16,100)
    assert 4*(F(1,4)+F(8,15))>(1+F(8,15)+F(15,100))**2
    for x in (F(8,15),F(8,5)):
        assert 4*x>(x+F(927,1000))**2
    assert F(665,100)>(F(21,10)+F(2,5))**2
    assert F(4*8,5)>(F(8,5)+F(2,5))**2
    assert F(1,4)/(F(1,100)**2)>1
    assert 17*(16+10000)*F(1,10**7)/2<F(1,2)
    assert F(18,100)/F(24,100)==F(3,4)
    return True

def allocation():
    def phi(t):
        return min(t/8,F(3,8)*(F(1,2)-t))
    def A(u,v):
        return F(3,4)*(F(1,2)-u-v)+2*u*v-phi(u)-phi(v)
    def psi(p,u):
        return (p+u)*(F(1,2)-p-u)-min(p/2,F(1,16))+p/8+phi(u)
    corners=(F(0),F(3,8),F(1,2))
    zeros=set()
    for u,v in product(corners,repeat=2):
        assert A(u,v)>=0
        if A(u,v)==0:
            zeros.add((u,v))
    assert zeros=={(F(0),F(1,2)),(F(1,2),F(0)),(F(3,8),F(3,8))}
    rows=0
    for i in range(161):
        p=F(i,320)
        c=F(1,8)
        assert psi(p,F(0))==(p*(c-p) if p<=c else (p-c)*(F(1,2)-p))
        if p<=c:
            assert (psi(p,F(3,8))==0)==(p==c)
        for j in range(161-i):
            u=F(j,320)
            assert psi(p,u)>=0
            rows+=1
    return rows

def projection(seed):
    """Test the two-sided local identities with arbitrary integer positions.
    The universal label gives pair coverage. No extremal assumption is used.
    """
    rng=Random(seed)
    n=9
    w=[F(rng.randrange(1,6),100) for _ in range(n)]
    def scalar(a,b):
        return sum(x*y*z for x,y,z in zip(a,b,w))
    def gram(q):
        basis=[]
        for col in q:
            v=list(col)
            for h in basis:
                c=scalar(v,h)/scalar(h,h)
                v=[x-c*y for x,y in zip(v,h)]
            if any(v):
                basis.append(v)
        def project(x):
            z=[F(0)]*n
            for h in basis:
                c=scalar(x,h)/scalar(h,h)
                z=[a+c*b for a,b in zip(z,h)]
            return z
        return basis,project
    # Role -1 outside, 0 leaf, 1 middle, 2 centre.
    big=[[rng.randrange(-1,3) for _ in range(n)] for _ in range(3)]
    small=[[1]*n]+[[rng.randrange(-1,3) for _ in range(n)] for _ in range(4)]
    R=[[int(i==2) for i in row] for row in big]
    V=[[int(i>=0) for i in row] for row in big]
    Z=([[int(i==1) for i in row] for row in big]+
       [[int(i>0) for i in row] for row in small])
    A=[[int(i==2) for i in row] for row in small]
    B=[[int(i==0) for i in row] for row in small]
    one=[1]*n
    D=[[sum(min(r[x],r[y])>=0 and r[x]+r[y]>=2 for r in big+small)-1
        for y in range(n)] for x in range(n)]
    def norm2(v):
        return scalar(v,v)
    for cols in (R,R+V+[one]):
        basis,proj=gram(cols)
        assert all(proj(v)==v for v in cols)
        td=sum(sum(w[x]*w[y]*v[x]*v[y]*D[x][y]
                   for x in range(n) for y in range(n))/norm2(v) for v in basis)
        l=sum(norm2(proj(z)) for z in Z)
        r=(td+norm2(proj(one))-sum(norm2(v) for v in R)-
           2*sum(scalar(b,proj(a)) for a,b in zip(A,B)))
        assert l==r,(seed,l,r)
        h=[dot(row,w) for row in D]
        assert td<=sum(scalar(v,[a*b for a,b in zip(v,h)])/norm2(v)
                       for v in basis)
    # Within one fixed group on the left the relative change in C
    # comes only from incidence on the right. There is no small-block leaf.
    gcentre=[rng.randrange(2) for _ in R]
    rows=[]
    for _ in range(3):
        vv=[max(c,rng.randrange(2)) for c in gcentre]
        vv0=[int(bool(a)) for a in vv]
        zz=[0 if c else rng.randrange(2)*v for c,v in zip(gcentre,vv0)]
        zz += [rng.randrange(2) for _ in small]
        zz[len(big)]=1
        fl=[2 if c else 1 if z else 0 if v else -1
            for c,z,v in zip(gcentre,zz,vv0)]
        fl += [1 if z else -1 for z in zz[len(big):]]
        d=[sum(min(i,row[y])>=0 and i+row[y]>=2 for i,row in zip(fl,big+small))-1
           for y in range(n)]
        C=[sum(i*z[y] for i,z in zip(zz,Z))-d[y] for y in range(n)]
        rows.append(C)
    _,p=gram(R)
    for j in (1,2):
        delta=[u-v for u,v in zip(rows[j],rows[0])]
        assert p(delta)==delta

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    print("Limit constants",limits())
    print("Local allocations",allocation())
    for seed in range(64):
        projection(seed)
    print("Projection and within-group identity instances",64)

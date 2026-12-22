"""Exact scalar checks for the integer trace bound and the nine-position theorem. Run with ordinary Python 3."""
from fractions import Fraction as F
from math import comb

if not __debug__:
    raise RuntimeError('Run with assertions enabled')

t = F(928,1000)
z, d = t*t, (1-t)**2
L, sigma = 1+2*t-2*z, F(33,100)
a = 1/z-1
w = a*(1-a)/(1-2*a)+d/z
assert 0 < a < F(1,2) and w < F(205557,10**6)
assert d == F(5184,10**6)
p0, p1, v = F(599,1000), F(700,1000), F(273,1000)
g0, g1, g2 = F(18,100), F(55,10000), F(49,1000)
assert g2 > g1 > d
assert -2-2*(t-z)-4*z+4*(2-z/2) > g0

def price(m,k,l,e,i,second):
    """i of e high positions in marked blocks. h bounds marked centres."""
    h = (0 if m==1 else 1 if m==2 else m) if second else 0
    qloss = (F(min(2,k-e),32)+F(max(0,k-e-2),48)
             if second else F(k-e,32))
    rad = m-1+k-F(9*e,16)-qloss-(1-sigma)**2*l
    if second:
        rad -= w*(h+F(i,16))
    c = (1-z)*(m-h)-2-2*(t-z)-z*k/2
    c += (F(8*i,10)+F(249*(e-i),500)) if second else e
    c += (2-z/2)*l
    j = k+l
    if m==1:
        target = [-2,-(p1 if second else p0),-v][min(j,2)]
        if second and k==l==1:
            target = -F(358,1000)
    elif m==2 and j==0:
        assert not second
        target = 0
    else:
        target = (g1 if m==2 else g2) if second else g0
    assert c>=target or 4*z*rad >= (target-c+2*sigma*l)**2, (
        m,k,l,e,i,second,c,rad,target)

def check_prices(second):
    n = 0
    for m in range(1,4):
        for k in range(9):
            for l in range(4):
                if second and m==2 and not k+l:
                    continue
                for e in range(k+1):
                    for i in range((e if second else 0)+1):
                        price(m,k,l,e,i,second)
                        n+=1
    return n

def scalar():
    q = 19
    P, R = p0+v, p1+F(358,1000)
    assert P>3*v and R>3*v
    assert 3*(q-F(9,2)) > 2*q
    assert 4*q < 7*(q-8)
    assert F(18,10)-F(16,10)>1-z
    assert 1-F(1,250)==F(996,1000)>z
    assert F(1,10) > d
    assert q*d/(2*q-9) < F(1,250)
    assert L-P>0 and (L-P)*(q-2)>q*d
    assert -L-q*d+g0*(q-1)>0 and g0>d
    # All colours have ordinary single centres.
    margins=[]
    for f in range(1,5):
        margins.append(L*(f-1)-q*d-f*P+g0*(q+f-1-3*f-comb(f,2)))
    # q <= 5f+1 or q >= 5f+1, using at most 6f ordinary plus D_0.
    assert L-P-5*d>0
    margins.append(5*(L-P-5*d)-L-d)
    assert min(margins)>0
    # Missing ordinary colour.
    assert L+d-R > 14*d
    assert g2-d > 8*d
    assert 2*q-4-2*(6+d)-(g2-d)>0
    return margins

def rounding_grid():
    n=0
    for i in range(1,1001):
        T = F(i,100)
        r = T - int(T)
        deficit = r*(1-r)/T
        if T>=1:
            assert 2*(r+deficit)<=T
            assert (T-1)*(1/T-z)<=z*a*deficit
        for j in range(21):
            s = F(j,20)
            assert (s-t*T)**2/T + z*a*deficit >= max(0,d*s-(1-z)*(1-s))
            n+=1
    return n

if __name__=="__main__":
    print("Price rows (base, rounded)",check_prices(False),check_prices(True))
    print("Branch margins",scalar())
    print("Extra rounding grid",rounding_grid())

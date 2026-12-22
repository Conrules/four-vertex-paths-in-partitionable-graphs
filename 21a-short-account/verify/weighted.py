"""Section 31. Case II and comparisons common to the two cases."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")

# Rational upper and lower bounds for sqrt(2) suffice away from equality.
lo,hi=F("1.41421356"),F("1.41421357")
assert lo*lo<2<hi*hi
b=F(3,2)-lo  # upper bound
A=F(3,2)
c=F(1,2)
p,v,w,t=map(F,(".773",".446",".32",".005"))

def test(m,k,l,e,tail=False):
    # target after adding sqrt(2). For m >= 3 it is rational exactly.
    if tail:
        target=c*m+w+hi
    elif m==1:
        target=hi-(2 if k+l==0 else p if k+l==1 else v)
    elif m==2:
        if k+l==0:
            assert e==0
            return True  # -sqrt(2)+sqrt(2) = 0
        target=hi+w
    else:
        target=c*(m-int(m<=5))+A
    r=m-1+F(31,32)*(k-e)-F(".4356")*l
    base=c*m-1-F(min(15,k-e),4)+F(5,4)*e
    gap=target-base-F("1.75")*l
    if gap<=0:
        return False
    assert r>0 and (gap+F(".68")*l)**2<=2*r,(m,k,l,e,gap,r)
    return (gap+F(".68")*l)**2==2*r

def local():
    rows=0
    eq=[]
    for m,k,l in product(range(1,7),range(23),range(4)):
        for e in range(k+1):
            rows+=1
            if test(m,k,l,e):
                eq.append((m,k,l,e))
    assert -1-hi-F(15,4)+4*F("1.75")>=w
    assert -1-hi-F(15,4)+6*F(5,4)>=w
    for l,e in product(range(4),range(6)):
        test(0,23,l,e,True)
    print("Local rows, tail checks and equalities",rows,24,eq)
    assert eq==[(2,0,0,0),(3,0,0,0),(3,15,0,0),(6,15,0,0)]
    for m in range(3,7):
        val=c*(m-int(m<=5))
        assert val>=c+(m-1)*F(1,16)+F(".1")
        if m>=4:
            assert val>=2*c+(m-2)*F(2,16)

def widths(q,h):
    D=F(q-h,5)
    M=D-h
    D4=F(q-h,4)
    M4=D4-h
    assert q-h+3*D4+F(q,2)>2*q+1
    assert 2*(q-h)+F(q,2)>2*q+1
    assert 3*(q-h)>2*q+1
    assert 11*M>2*q+1 and 9*M4>2*q+1
    assert 9*D4>2*q+1 and 12*D>2*q+1
    for j in range(3):
        assert (11-4*j)*M+j*4*D>2*q+1
        assert (11-4*j)*M+j*3*D4>2*q+1
        assert (9-3*j)*M4+j*3*D4>2*q+1
    assert lo-p-v-t>F(".09")*2 and lo-t>F(".09")*9
    assert F(".09")*(q-1)-hi-t-b*q>0
    assert (lo-p-v-t)*(q-1)-hi-t-b*q>0
    assert F(".016")*(M/2-2)>10*b+2*t
    print("Widths",q,h,M,M4)

def price():
    O=p+c+2*b
    U=4*b+2*c
    assert v<c and A-O>F(".055") and A-U>F(".156")
    assert max((10-3*j)*b+j*c for j in range(3))==U
    assert 2*(2+b+2*c+F(".10"))<7
    assert (A-U)*10-A>=11*t
    assert F(".055")-t>2*F(".016") and F(".156")-t>9*F(".016")
    assert F(".055")>=3*t
    for d in range(2,10):
        n=d-1
        T=F(n,16) if n<=4 else c-F(1,n)
        assert max(F(0),c+b-w)<=c
        assert min(c,F(d,16))+b-w<=T
        totals=[]
        for j in range(3):
            r=min(F(j),n*(c-T),F(n,2))
            gain=(c-T)*r-r*r/(2*n)
            value=((8-2*j) if d==2 else (10-3*j))*b+T*j+gain
            totals.append(value)
        B=max(totals)
        assert A*(d-1)-d*B>=t*(d+1)
        print("Marked",d,"price ceiling in millionths",-(-B*10**6//1),
              "margin in millionths",(A*(d-1)-d*B)*10**6//1)
    assert A*(10-1)-10*U>11*t
    print("Nonempty, unmarked",O,U)


def case_one():
    sigma,z=F('.34'),F('.5476')
    c,L,b,w=F('.4524'),F('1.3848'),F('.0676'),F('.32')
    def target(m,a):
        if m==1:
            return -2 if not a else -F('.75') if a==1 else -F('.42')
        if m==2:
            return w if a else F(0)
        return (m-1)*c+b if m<=5 else m*c+b

    count=0
    for m,k,l in product(range(1,7),range(22),range(4)):
        for e in range(k+1):
            r=m-1+F(31,32)*(k-e)-(1-sigma)**2*l
            G=c*m-1-L-z*min(14,k-e)/2+(3-z)*e/2+(2-z/2)*l
            diff=target(m,k+l)-G
            assert diff<=0 or r>0 and (diff+2*sigma*l)**2<=4*z*r, (m,k,l,e)
            count+=1
    assert -1-L-z*7+4*(2-z/2)>=w
    for m in range(3,7):
        assert target(m,0)>=c+(m-1)*b+b+F('.2')
    assert count==6072
    # Above the width cutoff, m=0 gives the smallest bound after cm.
    # Either e>=6 or l>=4 is immediate. For e<=5 use k=22.
    assert (3-z)*3>=1+L+7*z+w
    for e,l in product(range(6),range(4)):
        r=-1+F(31,32)*(22-e)-(1-sigma)**2*l
        diff=w+1+L+7*z-(3-z)*e/2-(2-z/2)*l
        assert diff<=0 or r>0 and (diff+2*sigma*l)**2<=4*z*r
    print("Local parameter rows",count,"and 24 tail checks")


    assert 2*c+3*F(1,8)<=4*c
    assert A==F('1.5')
    assert L+b-F('.75')-c-2*b>F('.055')
    assert L+b-4*b-2*c>F('.156')
    assert 9*(L+b)-10*(4*b+2*c)>F('.11')
    assert L-F('.75')-F('.42')-F('.01')>=F('.18')

if __name__=="__main__":
    print("Case I")
    case_one()
    print("Case II")
    local()
    for q,h in ((1024,14),(1400,21),(1000,15),(1500,22)):
        widths(q,h)
    price()
    for d,B0 in enumerate((687,867,935,976,1044,1094,1129,1156),2):
        assert F('1.4524')*(d-1)-d*F(B0,1000)>F('.01')*(d+1)
    assert F('.156')-F('.01')>=9*F('.016')
    assert F('.055')-F('.01')>=2*F('.016')
    assert F('.016')*(F(182,2)-2)>10*b+F('.02')

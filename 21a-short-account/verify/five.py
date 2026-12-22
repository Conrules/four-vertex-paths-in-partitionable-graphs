"""Five-colour checks, with exact rational arithmetic and integer squaring."""
from itertools import product
from coefficients import F, row
from sparse import lower_sqrt

p, v, w, h4, g, one, full = row('.5636 .262 .146 .128 .28 .684 .660')
a = p-v


def local(m, j, k, e, i):
    # j counts all Q roles outside the anchor blocks, including residuals.
    l = j-k
    b = m-1+F(15*k,16)-F(e,2)
    C = -2-(k-F('1.48')*e)/2
    omega = F('.68')**2*i+F(l-i,3)
    theta = F('.68')*i+F('.592')*(l-i)

    def passes(target, boost=0):
        if C+F(3*l,2) >= target:
            return
        r = b+boost-omega
        need = target-C-2*theta+F(l,2)
        assert r > 0 and max(need, 0)**2 <= 4*r, (
            m, j, k, e, i, target, r, need, boost)

    if m == 0:
        assert j >= 3
        passes((-2, -one, -full)[j-3])
        if j == 4 and e:
            passes(F('-.260'))
        if j >= 4 and k > e:
            passes(F('-.646'), F(1,16))
    elif m == 1:
        passes((-2, -p, -v, -w, -h4)[j])
        if j == 1 and e == 0:
            passes(F('-.5'), F(k,16))
        if j == 2 and k == 2 and e == 0:
            passes(F('-.172'), F(k,16))
    elif m == 2:
        passes(g if j else 0)
    else:
        passes(F('.82'))


def coefficients():
    count = 0
    for m in range(6):
        for j in range(0 if m else 3, 6-m):
            for k in range(j+1):
                for e, i in product(range(k+1), range(j-k+1)):
                    local(m, j, k, e, i)
                    count += 1
    print("Five-colour local patterns", count)
    assert F('.172') * 8 < 2
    assert (F('3')-F('.172'))**2 <= 8
    for s, t in product(row('0 .56'), row('0 .5')):
        assert 3*s*(1-s)+2*(1-s)*(2-t)+t*(2-t) >= F('2.4992')
    assert 3*F('.56')-3+4+F('.172')*4 < 1+F('2.4992')
    assert 2*(2+F('1.48'))+F('.5') < 8
    assert (1+F('.56')/3)/2 > F('.592')
    for r in range(4):
        f = 5-r
        for b, T in product(range(1, f), (0,) if r >= 2 else (0, 2)):
            upper = v*(8-2*r-T)+(F('.5')-v)*b*(2-T)+a*(f-1-b)+F('.646')*T
            assert upper <= f-1
            assert (upper == f-1) == (b == f-1 and T == 0)


def weak():
    assert 8*v+5*a+(one-v)*F('.9') < 4
    margin = []
    for data in ('0 .9 1.65 0 .344 .146', '0 1.65 2.5 .4 .675 .146',
                 '1 .71 1.04 .1 .426 .262', '1 1.04 1.5 .1 .426 .146',
                 '1 1.5 2 .3 .592 .146', '1 2 2.45 .55 .799 .146'):
        r, lo, hi, t, c, beta = row(data)
        f = 5-r
        assert 6-2*t-(4-2*t)*lower_sqrt(2) < c
        assert lo > c and lo >= f*t**2/2
        assert one+p-2*beta > 0
        for T in (lo, hi):
            lam = (p-beta)/(T-c)
            for j, cost in enumerate((p,v,w,h4), 1):
                assert cost <= beta+lam*max(0, T-j*c)
            rhs = beta*(8-r-T)+one*T+lam*(T*T+(2-r-8*t)*T+4*f*t*t)
            assert rhs < 4-r
            margin.append(4-r-rhs)
    print("Minimum interval endpoint margin", min(margin))
    for n in range(5):
        assert (4-F('.536')-F('.037')*n)**2 <= 4*(3-F(n,16))
    assert (4-F('2.45'))/3 < F('.517')
    assert 3*F('.517')-1-F('.517')**2 < 1-F('.517')
    assert 2*(1-F('.517')) > F(2,3)
    assert 1-F(3,16) > F(2,3)
    assert 7*v+a*F('.517')+F('.274')*3+F('.074')*F(2,3) < 3
    assert F('.172')*F('5.5') < 1
    assert (4-8*v) == F('1.904') and one-v == F('.422')
    assert 8-(4-8*v)/a < F('1.69') and (one-v)/a - 1 < F('.4')
    for d in range(1,6):
        lo = max(F('2.5'), (4-8*v-a*d)/(one-v))
        hi = 2+F(4,d+1)
        def residual(T):
            return 1+F('.172')*(F('1.69')+F('.4')*T)-(d-1)*(T-2)
        K = max(residual(lo), residual(hi))
        if d >= 4:
            assert K < 0
            continue
        if d == 1:
            assert lo > F('3.79') and K < F('1.57') and 3*lo-10 > 1
            cap = F('1.57')
        else:
            if d == 2:
                assert lo > F('3.08')
            cap = F('.60')
            assert K < cap
        upper = 8*v+a*d+F('.274')*hi+F('.124')*cap+F('.074')*F('.60')
        assert upper < 4
    print("Centreless estimates passed")


def active():
    assert 3*F('.82') > 1 and 3*g > p and p+v < 1
    assert 2*p+v < 1+2*g and 4*v < 1+g and p < 3*v
    assert v/2 < w and p >= 2*v and p-2*w >= v
    assert 3*p+2*w < 2 and 3*p+v < 2
    assert 3-7*v == F('1.166') and (3-7*v-(one-v)*F('.71'))/a > F('2.87')
    s, t = row('.131 .049')
    assert w >= s and F('.54') > 2*v and p >= 3*s and a >= s
    assert (p-v-s)*F('.49') >= v*F('.13')
    assert 2*s == v and s+t >= w and 3*t >= w
    for T in row('0 .71'):
        assert 4*p+4*max(s*(1-T), t*(2-T))+one*T < 3
        assert (3-7*v-3*a-(one-v-F('.4'))*T)/F('.4') > F('.61')
    assert F('2.87')+2*F('.61') > 4
    assert (2-6*v)/a > F('1.419')
    assert F('2.5')*F('.419')-F('.48') > 2*v
    for A in row('0 1'):
        assert v+a*A+v*(2-A) <= p+v
        assert v+a*A+w*(2-A/2) <= p+v
    for m in row('0 1'):
        b = (4-m)/2
        assert v*m+v+w*(b-1) <= F('.610')
        assert v*m+F('.172')*b <= F('.610')
    assert 2*p+v+F('.610') == F('1.9992')
    assert 2*(p+v)+v < 2
    print("Active and inactive comparisons passed")


if __name__ == '__main__':
    coefficients()
    weak()
    active()

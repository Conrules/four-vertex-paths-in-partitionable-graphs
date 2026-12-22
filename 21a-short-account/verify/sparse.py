"""Rational verification of the zero- and one-anchor estimates."""
from math import isqrt
from itertools import product
from coefficients import F, base, parameters, row

RATES = {
    5: row('7.950 5.334 1.301 .006'),
    6: row('9.540 6.924 1.306 .138'),
    7: row('11.131 8.514 1.444 .237'),
    8: row('12.671 10.029 1.621 .289'),
}

COST = {
    5: row('.45 .799 .293 .403 .794 5.665625'),
    6: row('.40 .778 .269 .269 .802 6.798750'),
    7: row('.40 .778 .269 .102 .867 7.931875'),
    8: row('.36 .776 .265 .082 .925 9.222144'),
}


def lower_sqrt(x):
    x = F(x)
    return F(isqrt(x.numerator * 10**30 // x.denominator), 10**15)


def labels(q):
    tau, psi, (one, full) = parameters(q)
    p, v = psi[1:3]
    a0, a1, b, c = RATES[q]
    assert (p - v) * b >= one - v and (p - v) * c >= full - one
    for r, a in enumerate((a0, a1)):
        f = q + 1 - r
        assert v * (q + f - 1) + (p - v) * a < base(q, f)
        if not r:
            assert a - (b + c) * F('1.42') > f
        elif q > 5:
            assert a - b * F('.55') > f
        else:
            assert a - b * F('.55') > F('4.61')
            assert 5 * p + 3 * (3 * v - p) + F('.55') * one < base(q, f)
            assert 5 * p + 3 * v + F('.55') * one < base(q, f)
            assert one - 4 * v + (4 * v - p) * b > 0
            for T in (0, F('.55')):
                bound = 5 * p + v * (F('4.4') - 4 * T) + (4 * v - p) * (5 - a + b*T) + one*T
                assert bound < base(q, f)
    margins = []
    for data in ('0 1.42 3 .3 .592', '1 .55 1.5 0 .344',
                 '1 1.5 2.5 .3 .592', '1 2.5 3 .575 .820'):
        r, lo, hi, t, cap = row(data)
        f = q + 1 - r
        assert 6 - 2*t - (4 - 2*t) * lower_sqrt(2) < cap
        assert lo > cap and lo >= f * t**2 / 2
        for T in (lo, hi):
            for full in (0, (1-r)*T):
                A = (a1 if r else a0) - b*T - c*full
                lhs = (T-cap)*A
                rhs = T*T + (2-r)*T - 2*t*(q*T+full) + f*q*t*t
                assert lhs - rhs > F('.09')
                margins.append(lhs-rhs)
    return min(margins)


def rank_tests(q):
    b, P, V, W, A, B = COST[q]
    tau = parameters(q)[0]
    z = tau**2
    assert B == base(q, q+1)
    assert b >= F(2, q)
    assert (1 + b/2 - z/4 + 2*tau)**2 >= 8*z
    assert 1 - (q-2)*b <= -F('.35')
    for j in range(1, q+1):
        K = 1 + (j+2)*b
        assert (K-(1-b))**2 <= 8*b*j
        assert K - 2*lower_sqrt(2*b*j) < 1
        if j >= 3:
            assert K**2 <= 8*b*j
        if j == 1:
            assert K/3 - F(1,9) < 2*b and K > F(2,3)
    def price(m, j):
        return 2 + 2*(tau-z) - (1-z)*m + z*(j+1-m)/2 - 2*tau*lower_sqrt(j)
    assert price(0, q-1) + (1-(q-2)*b)/2 < W
    assert price(0, q) + b/2 < A
    for j in range(1, q+1):
        for m in range(1, j+2):
            L = 1 + (j+2)*b + (1-m)*(1-b)
            upper = price(m, j) + L/2 - lower_sqrt(2*b*j)
            assert upper < (P if (m,j) == (1,1) else V), (q, j, m, upper)
    cp = min(A - W, F(q-3, 4))
    margins = []
    for T, d in product((3, 2*q), (1, q+1)):
        expr = V*(2*q-T) + (P-V)*d + A*T - cp*d*(T-2)
        assert expr < B
        margins.append(B-expr)
    if q != 5:
        M = max(V, W)
        for mass in (0, 4, 6):
            expr = 2*q*M + (A-M)*mass - F(q-4,4)*max(0,mass-4)
            assert expr < B
            margins.append(B-expr)
    else:
        assert 10*W+4*(A-W) < B and price(1,2) < F('.234')
        assert F('1.341')**2 < 4 * F('.45')
        for x in map(F, (0, 1, 2)):
            D = F('.45') - F('1.341')*x + x*x
            last = 10*W - (W-V)*x - D + (A-W)*(6-4*x) - (1+2*x)*(2-2*x)/4
            assert last == F('5.426') - F('.833')*x < B
        margins.append(B-10*W-4*(A-W))
    return min(margins)


def test_sparse():
    for q in range(5, 9):
        print(q, "label margin", labels(q), "final margin", rank_tests(q))
    for a in range(1,5):
        s = min(F(1), F(a, 2))
        assert 3*s-F(a, 2)-3*s*s/a <= F(1, 2)
        assert (3*s-F(a, 2)-3*s*s/a == F(1, 2)) == (a in (2,3))


if __name__ == '__main__':
    test_sparse()

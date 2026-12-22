"""Exact arithmetic for the variance bound and the cases with at most one anchor. Run with Python 3.9+."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

if not __debug__:
    raise SystemExit("Run without -O")


def row(s):
    return tuple(map(F, s.split()))


def base(q, f, t):
    return (1 + 2 * t * (1 - t)) * (f - 1) - q * (1 - t) ** 2


@lru_cache(None)
def variance(q, b, l):
    return F(b, 32) + F(49, 100) * l - (F(b, 8) - F(7, 10) * l) ** 2 / (q + 1 - F(b, 2))


@lru_cache(None)
def worst(q, k, e, l):
    return max(variance(q, b, l) for b in range(k - e + 1))


def check_prices(q, t, psi, weak, gamma=F(0), triple=F(0), high=F('1.19')):
    """psi includes the cost 2 at zero. weak is for nonanchor Q counts q,q+1."""
    assert len(psi) == q + 1 and len(weak) == 2
    z = t * t
    assert z <= high <= 2 and 2 + high + z / 2 < 2 * q
    count = 0
    for m in range(q + 2):
        for j in range(q - 1 if not m else 0, q + 2 - m):
            if m == 0:
                target = -2 if j == q - 1 else -weak[j - q]
            elif m == 1:
                target = -psi[j]
            elif m == 2:
                target = gamma if j else 0
            else:
                target = triple
            for k in range(j + 1):
                l = j - k
                for e in range(k + 1):
                    count += k - e + 1
                    C = (1 - z) * m - 2 - 2 * (t - z) - (z * k - high * e) / 2
                    if C + (2 - z / 2) * l >= target:
                        continue
                    b0 = m - 1 + k - F(9 * e, 16) - worst(q, k, e, l)
                    rem = target - C - (F('1.4') - z / 2) * l
                    assert b0 > 0 and max(rem, 0)**2 <= 4 * z * b0, (
                        q, m, j, k, e, b0, target, rem)
    return count


def few(q):
    """Strong-retention section at mass 2q."""
    assert 4 * 5 > q
    for j in range(5, q + 1):
        c = max(0, (q - 2 - j) // 2)
        assert max(0, 3 - F(4 * c, q))**2 < F(16 * j, q)


def few_anchors(q):
    t, p, v, a = row('0.80 .705 .370 .970' if q <= 12 else
                     '0.75 .742 .410 1.10' if q <= 15 else
                     '0.70 .777 .450 1.17')
    count = check_prices(q, t, (2, p) + (v,) * (q - 1), (a, a))
    for r in (0, 1):
        f = q + 1 - r
        b = base(q, f, t)
        assert b > v * (2 * q - r) + (p - v) * f + (a - v) * F('.9')
        assert b > v * (2 * q - r) + (p - v) * 6 + (a - v) * 3
    for T in (F('.9'), 3):
        assert 6 * (T - F('.344')) > T * (T + 2)
    b = F(1, 4)
    assert b >= F(2, q)
    for j in range(1, q + 1):
        for m in range(1, j + 2):
            L = 1 + (j + 2) * b + (1 - m) * (1 - b)
            if (m, j) == (1, 1):
                assert F(1, 9) < 2*b and L - F(1, 3) - 6 * b <= 0
            else:
                assert max(L, 0)**2 <= 8*b*j
    assert 1 + 3 * (1 - (q - 2) * b) < 0
    assert 2 * (2 + 3 * b) < q - 2
    t = F('.70')
    z = t * t
    assert 8*z <= (1 + b/2 + 2*t - z/4)**2
    p, v, w, a = row('.923 .421 .291 1.266')
    Fq = F('.052') * q + F('.330')
    assert Fq <= a
    for m in range(q + 2):
        for j in range(max(1, m - 1) if m else q - 1, q + 1):
            L = 1 + (j + 2) * b + (1 - m) * (1 - b)
            C = 2 + 2*(t - z) - (1 - z)*m + z*(j + 1 - m)/2
            if m == 0:
                fee, target = (b/2, Fq) if j == q else ((1 - (q-2)*b)/2, w)
                assert max(0, C + fee - target)**2 <= 4*z*j
            else:
                target = p if (m, j) == (1, 1) else v
                # sqrt(2b) >= 7071/10000
                assert F('0.7071')**2 <= 2*b
                assert max(0, C + L/2 - target)**2 <= (2*t + F('.7071'))**2*j
    B = base(q, q + 1, t)
    assert 2*q*v + 10*(Fq - v) < B
    assert a - w <= F(q - 3, 4)
    for T, d in product([3, 2*q], [1, q + 1]):
        assert v*(2*q-T) + (p-v)*d + a*T - (a-w)*d*(T-2) < B
    return count


if __name__ == '__main__':
    total = 0
    for q0 in range(9, 19):
        few(q0)
        n = few_anchors(q0)
        total += n
        print("q", q0, "local cases", n, "r=0,1 OK")
    print("Total", total)

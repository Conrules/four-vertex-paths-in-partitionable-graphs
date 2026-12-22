"""Exhaustive comparisons in the case of at least two anchors."""
from itertools import combinations_with_replacement
from coefficients import F, parameters, base

GAMMA = F('.28')


def direct_bounds(q, f):
    p, v, w = parameters(q)[1][1:4]
    if f <= 3:
        return 3 * v, 2 * v + (w / 2 if f == 3 else 0)
    if f == 4:
        return 3 * v, (3 * v if q == 5 else 2 * v + w)
    if (q, f) == (7, 5):
        return 3 * v, 3 * v
    if (q, f) == (8, 5):
        return F('1.01'), F('.92')
    if (q, f) == (8, 6):
        return F('1.1045'), F('1.051')
    assert f == q - 1
    return p + 2 * v, None


def check_direct(q):
    psi = parameters(q)[1]
    p, v, w = psi[1:4]
    assert w == max(psi[3:7]) and p < 2 * v and w < v
    assert 3 * w < 2 * v
    assert base(q, 0) + F('.88') * (q - 1) > 0
    assert base(q, 1) + GAMMA > 0
    assert base(q, 1) + GAMMA * (q - 1) > p
    assert 3 * v < base(q, 2)
    assert base(q, 2) + GAMMA * (q - 3) > 5 * v
    assert base(q, 2) + GAMMA * (q - 2) > 2 * p
    assert 2 * (3 * v) < base(q, 3)
    for f in range(2, q):
        P, U = direct_bounds(q, f)
        assert f * v + GAMMA <= 2 * q - 8
        if U is None:
            continue
        assert P >= U >= 2 * v and P >= 3 * v
        for h in range(2, f):
            for a in (F(0), F(1)):
                main = v + (p - v) * a
                assert main + w * (2 - a / h) <= 3 * v
                if q == 7:
                    assert main + psi[7] + w * (1 - a / h) / h < 3 * v
                if q == 8 and f >= 5:
                    assert main + psi[7] + w * (1 - a / h) <= P
                    if f == 6:
                        assert main + v + (w if h < 5 else psi[5]) * (1 - a / h) < P
    if q == 8:
        assert max(2 * v + psi[7], v + psi[7] + 2 * w) < F('.92')
        assert max(3 * v, 2 * v + 2 * w, v + 4 * w) < F('1.051')


def outdegrees(m):
    for a in combinations_with_replacement(range(m), m):
        if all(2 * sum(a[-j:]) <= j * (2 * m - j - 1) for j in range(1, m + 1)):
            yield a


def check_anchors(q, f):
    p, v, w = parameters(q)[1][1:4]
    P, U = direct_bounds(q, f)
    J = 2 * v + w / 2
    B = base(q, f)
    if f == 3:
        B += GAMMA * max(0, q + 2 - F(17, 2))
    y = (P - p) / v
    def C(h):
        return max(3 - p / v, 2 - F(1, h)) if h else y
    margins = []
    full = partial = 0
    for d in range(f + 1):
        mass = v * (q + f - 1) + (p - v) * d
        if mass <= B:
            margins.append(B - mass)
            continue
        for m in range(d + 1):
            t = f - m
            assert d == f or U is not None
            direct = d * p + m * (P - p) + ((f - d) * U if d < f else 0)
            if direct <= B:
                margins.append(B - direct)
                continue
            assert m >= 1
            for a in outdegrees(m):
                if d == f:
                    if any(e + t == 0 for e in a):
                        continue
                    loss = sum(min(p - v, v / (e + t)) for e in a)
                    bound = f * p + v * (2 * f - q + 1) - loss
                    full += 1
                else:
                    assert t in (1, 2) or (t == 3 and f == 4 and d == m == 1 and q >= 6)
                    assert (f + (f - d if t == 3 and q == 8 else 0)) * v + GAMMA < 2 * q - 8
                    V = [0, v, 2 * v, J][t]
                    R = (B - d * p - (f - d) * U) / v
                    assert R > 0
                    payment = sum(e * max(0, min(y, R - i * y)) for i, e in enumerate(a))
                    ceiling = sum(C(e + t) for e in a) - payment
                    if t <= 2:
                        ceiling = min(ceiling, sum(max(y, C(e + t - 1)) for e in a))
                    bound = d * p + (f - d) * V + v * ceiling
                    partial += 1
                assert bound < B, (q, f, d, m, a, bound, B)
                margins.append(B - bound)
    assert min(margins) > 0
    print(q, f, "full", full, "partial", partial, "minimum margin", min(margins))


def test_anchors():
    for q in range(5, 9):
        check_direct(q)
        for f in range(3, q):
            check_anchors(q, f)


if __name__ == "__main__":
    test_anchors()

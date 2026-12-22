"""Exact checks of the partition estimate for q = 5, 6, 7, 8.

Every square root comparison is made by squaring rational numbers.
Run under Python 3.9 or later. The scripts have no external dependencies.
"""
from fractions import Fraction as F

if not __debug__:
    raise SystemExit("Run without -O so all assertions are checked.")


def row(s):
    return tuple(map(F, s.split()))


def parameters(q):
    assert q in range(5, 9)
    if q < 8:
        tau = F('.925')
        psi = row('2 .63094 .31679 .17527 .12312 .12808 .17359 .24985')
        weak = row('.72529 .72705 .77023 .84466')[q - 5:q - 3]
    else:
        tau = F('.912')
        psi = row('2 .64205 .32639 .18094 .12359 .12255 .16150 .23076 .32401')
        weak = row('.838 .929')
    return tau, psi[:q + 1], weak


def base(q, f):
    tau = parameters(q)[0]
    return (1 + 2 * tau * (1 - tau)) * (f - 1) - q * (1 - tau) ** 2


def test_coefficient(q, m, k, l, e):
    tau, psi, weak = parameters(q)
    z = tau ** 2
    h = F('1.19')
    b = m - 1 + F(15, 16) * k - F(e, 2)
    C = (1 - z) * m - 2 - 2 * (tau - z) - (z * k - h * e) / 2
    if m == 0:
        assert k + l >= q - 1
        target = -2 if k + l == q - 1 else -weak[k + l - q]
    elif m == 1:
        target = -psi[k + l]
    elif m == 2:
        target = F('.28') if k + l else F(0)
    else:
        target = F('.88')
    if C + (2 - z / 2) * l >= target:
        return
    radicand = b - F(l, 4)
    need = target - C - (1 - z / 2) * l
    assert radicand > 0 and max(need, 0) ** 2 <= 4 * z * radicand, (
        q, m, k, l, e, target, radicand, need)


def test_prices():
    for q in range(5, 9):
        tau, psi, weak = parameters(q)
        assert 3 * (2 + F('1.19')) + tau ** 2 / 2 < 2 * q
        assert q - 3 - F('1.19') > 2 * psi[2]
        assert all(x <= psi[2] for x in psi[2:])
        count = 0
        for m in range(q + 2):
            for j in range(q - 1 if not m else 0, q + 2 - m):
                for k in range(j + 1):
                    for e in range(k + 1):
                        test_coefficient(q, m, k, j - k, e)
                        count += 1
        print("Partition coefficients", q, count, "patterns")


if __name__ == "__main__":
    test_prices()

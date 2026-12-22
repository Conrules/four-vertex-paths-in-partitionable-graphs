"""Exact costs from the refined height estimate, using threshold tau squared."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from variance import base

SCALE = 10**6


@lru_cache(None)
def variance(q, b, l):
    return F(b, 32) + F(l, 2) - (F(b, 8) - F(l, 2))**2 / F(q+1, 2)


@lru_cache(None)
def worst(q, ordinary, l):
    return max(variance(q, b, l) for b in range(ordinary+1))


def sqrt_floor(x):
    root = isqrt((x.numerator * SCALE**2) // x.denominator)
    assert root**2 * x.denominator <= SCALE**2*x.numerator < (root+1)**2 * x.denominator
    return F(root, SCALE)


@lru_cache(None)
def phi(z, b, H):
    assert H >= 0
    if b <= 0:
        return H
    if H**2 <= z*b:
        return sqrt_floor(4*z*b)
    return H + z*b/H


def loss(q, f, tau, m, j, restricted=None):
    """j counts nonanchor Q roles only. Return an upper bound for -G."""
    z = tau*tau
    C = (1-z)*m - 2 - 2*(tau-z)
    fee = -1  # G capped at 1
    cases = 0
    for k in range(int(restricted == 'pure'), j+1):
        l = j-k
        H = max(0, F(2*k+1-q-f+m, 2))
        for e in range(k+1-int(restricted == 'pure')):
            bmax = k-e-int(restricted == 'pure')
            cases += bmax+1
            E = worst(q, bmax, l)
            if restricted == 'ten' and not l and not e:
                # One of the j roles is in a colour with K >= 10.
                E = min(E, F(1, 160)+F(j-1, 32))
            b = m-1+k-F(9*e, 16)-E
            v = -C+z*k/2-e-(2-z)*l
            if v-H > fee:
                fee = max(fee, v-phi(z, b, H))
    return fee, cases


@lru_cache(None)
def local(q, f, tau):
    assert q >= 13 and 0 <= f <= q-2 and 0 < tau <= 1
    psi = [F(2)]
    gamma = triple = F(1)
    count = 0
    for m in range(1, q+2):
        for j in range(q+2-m):
            fee, n = loss(q, f, tau, m, j)
            count += n
            assert fee <= 2, (q, f, m, j, fee)
            if m == 1:
                if j:
                    psi.append(max(0, fee))
            elif m == 2:
                assert fee <= 0, (q, f, m, j, fee)
                if j:
                    gamma = min(gamma, -fee)
            else:
                triple = min(triple, -fee)
    gamma = min(gamma, triple)
    assert gamma > 0
    return tuple(psi), gamma, triple, count


def ten(q, f, tau):
    """Costs per atom using a label in a colour with at least ten real squares."""
    p = loss(q, f, tau, 1, 1, 'ten')[0]
    v = loss(q, f, tau, 1, 2, 'ten')[0]
    psi = local(q, f, tau)[0]
    return p, max(v, *psi[3:])


def pure(q, tau):
    return (None,) + tuple(loss(q, 2, tau, 1, j, 'pure')[0] for j in range(1, q+1))


def quadratic(tau, slope):
    """Maximum of slope*x - (x-tau)_+^2 for 0<=x<=1."""
    x = min(1, max(0, tau + slope/2))
    return max(0, slope*x - max(0, x-tau)**2)


if __name__ == '__main__':
    for Q in range(13, 19):
        t = F('.815')
        for f0 in (2, 3):
            print(Q, f0, tuple(float(x) for x in ten(Q, f0, t)))
        t = F('.862')
        ps, g, h, n = local(Q, 2, t)
        pp = pure(Q, t)
        w = max([0]+[pp[j]+(3-j)*g/2 for j in range(2, Q+1)])
        diff = base(Q, 2, t)+2*g-2*w-quadratic(t, pp[1]+g-w)
        print(Q, 'pure', n, float(g), float(w), float(diff))

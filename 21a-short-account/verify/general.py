"""Exact certificates for the bounded range in the arbitrary-colour theorem.

The JSON file contains only trial parameters. Each trial is tested for all
applicable cases. All comparisons are rational, including comparisons with
outward-rounded square roots. No numerical optimisation package is needed.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement
import json
from math import isqrt
from pathlib import Path

from coefficients import F
from sparse import lower_sqrt

RANGES = ((37, 120), (43, 125), (47, 130), (54, 140), (60, 150),
          (67, 155), (85, 180), (105, 200), (130, 220), (160, 240))
S = 10**12


def target(q):
    assert 9 <= q <= 160
    return next(F(n, 1000) for end, n in RANGES if q <= end)


def two_small(q, L):
    """No anchors, q in {9,10}. Bounds are in the order P,V,W,F."""
    assert q in (9, 10) and L == F('.12')
    t, b = F('.8'), F('.24')
    z, l0 = t*t, t-t*t
    assert b >= F(2, q)
    assert (1 + b/2 - z/4 + 2*t)**2 >= 8*z
    P, V, W, A = F('.848'), F('.338'), F('.335'), F('.901')
    if q == 9:
        A = F('.840')

    def psi(m, j):
        return 2 + 2*l0 - (1-z)*m + z*(j+1-m)/2 - 2*t*lower_sqrt(j)

    for j in range(1, q+1):
        for m in range(1, j+2):
            rhs = psi(m, j) + (1+(j+2)*b+(1-m)*(1-b))/2 - lower_sqrt(2*b*j)
            assert rhs <= (P if m == j == 1 else V)
    assert psi(0, q-1) + (1-(q-2)*b)/2 <= W <= V
    assert psi(0, q) + b/2 <= A
    c = min(A-W, F(q-3, 4))
    assert A-V <= c
    lhs = (1 + 2*l0 - (1-t)**2)*q + (3*q + 2*l0 + 3*L/2)*L
    assert V*(2*q+L) + 2*(9*q//16+1)*(A-V) < lhs
    for d in (1, q+1):
        for T in (0, 2):
            assert V*(2*q+L-T) + (P-V)*d + A*T < lhs


def groups(q, L, w, a, b):
    """Return bounds with and without index one, and H_0."""
    c = 2*b
    K = [w+a+(j-1)*b for j in range(q+1)]
    active = [j for j in range(1, q+1) if K[j]**2 > 4*c*j]
    H = max(0, a*a/4-c)
    G = F(0)
    for n in range(1, 1//b+1):
        v = min(a/2, F(1, n))
        G = max(G, n*(a*v-v*v-c))

    @lru_cache(None)
    def V(l, h):
        return max([0]+[K[j]-2*lower_sqrt((j-h)*c) for j in active if j >= l])

    def side(l, m):
        return min(w, V(l, 0), m*V(l, 1)**2/4)

    B0 = w
    for l, m in combinations_with_replacement([j for j in active if j >= 2], 2):
        B0 = max(B0, side(l, m)+side(m, l))
    B = max(B0, w+G, w+H+V(2, 1)**2/4)
    for h in range(2, q+1):
        B = max(B, w+G+V(h+1, h)**2/(4*h), w+K[1]-1-h*c-L/(h-1))

    if active:
        assert 5*(q-max(active)+L) > 2*q+L
        v = {j: min(w, K[j]-2*lower_sqrt(j*c)) for j in active}
        v[1] = w+G
        for n in (3, 4):
            if n*(q-max(active)+L) > 2*q+L:
                continue
            for indices in combinations_with_replacement(active, n):
                if indices.count(1) > 1 or n*(q+L)-sum(indices) > 2*q+L:
                    continue
                cost = sum(v[j] for j in indices)
                B = max(B, cost)
                if 1 not in indices:
                    B0 = max(B0, cost)
    return B, B0, H


def rank_test(q, L, triple):
    iz, it, iu = triple
    z, t, mu = F(iz, 1000), F(it, 2000000), F(iu, 2000000)
    b, c, a = z*z, 2*z*z, 4*z-z*z
    g, w, A = 1-b, 1-b-t, 1+3*b-a
    theta = a-2*lower_sqrt(c)
    assert 0 < z <= F(1, 2) and (a+(q-1)*b)**2 <= 4*c*q
    assert theta <= t <= g and 0 <= mu <= min(t, F(1, 2))
    B, B0, H = groups(q, L, w, a, b)
    Hmu = max(0, max(0, a-mu)**2/(4*(1-mu))-c)
    alpha = 0
    for j in range(2, q+1):
        m = a+(j-1)*b+2*mu-t
        if m > 0 and m*m > 4*(j+2*mu)*c:
            if q-2-j+L <= 0:
                alpha = None
                break
            alpha = max(alpha, (m-2*lower_sqrt((j+2*mu)*c))/(q-2-j+L))

    def weak(j, cap):
        loss = cap+j*c/cap if cap**2 <= j*c else 2*lower_sqrt(j*c)
        return g+w+a+(j-1)*b-loss

    leaf = weak(q-1, 1-L)
    nu = max(0, weak(q, 2-L))
    lhs = (2*q+L)*L

    def accepts(r, unresolved):
        f = q+1-r
        if (r >= 2 and 2*t > g) or (r <= 1 and (mu or leaf > 0)):
            return set()
        reserve = q-1+2*b-A+w-max(0, r-1)*t-2*(g+w)*(r <= 2)
        if r and reserve < 0:
            return set()
        head = lhs-r-(A-w)*(2*q-r+L)+max(0, r-1)*t
        if r == 0:
            ok = set()
            for D in unresolved:
                J, price = (1, B) if D == 0 else (9*q//16, B0)
                if q-2-J+L >= 2*nu and head > 2*nu*J+f*price:
                    ok.add(D)
            return ok
        # In this branch D is nonnegative. Scale each affine expression
        # only once, downwards, to avoid a Fraction operation per case.
        def affine(x, y):
            a0, a1 = (x*S)//1, (y*S)//1
            return lambda d: a0+d*a1 > 0
        diff = head-f*B
        if not mu:
            x = affine(diff, B-r*H)
            y = affine(diff-r*theta, B)
            return {d for d in unresolved if x(d) or y(d)}
        ok = set()
        if 1 in unresolved and reserve >= mu and diff+B > r*Hmu:
            ok.add(1)
        if alpha is not None:
            x = affine(diff, B-r*Hmu-(2*q-2)*alpha)
            limit = min(f, reserve//mu)
            if 2*mu > t:
                limit = min(limit, (4*mu)//(2*mu-t))
            ok.update(d for d in unresolved if 2 <= d <= limit and x(d))
        return ok

    return accepts


def height_prices(q, f, i):
    """Upper bounds for -G in units of 1/S. All k and l are considered."""
    assert 0 < i and 2*i*i <= 10**6
    z, l0 = i*i*(S//10**6), i*(1000-i)*(S//10**6)
    hden = 2*(q-2)
    prices = []
    for m in (1, 2):
        v = [0]*(q+2-m)
        for k in range(q+2-m):
            h = max(0, (2*k+1-q-f)*(q-2)-2*q)
            H = h*S//hden
            base = (2-m)*S+m*z+2*l0+z*k//2
            for l in range(q+2-m-k):
                first = H+3*l*S//2
                if first >= base:  # All subsequent prices are nonpositive.
                    break
                zb = max(0, 16*(m-1)+15*k-4*l)*(z//16)
                if h*h*S > zb*hden*hden:
                    val = H+zb*hden//h
                else:
                    val = 2*isqrt(zb*S)
                v[k+l] = max(v[k+l], base-max(first, l*S//2+val))
        prices.append(v)
    return prices[0], max(prices[1])


def group_price(q, f, L, premiums):
    """Largest sum over possible lists of group indices, in units of 1/S."""
    r = q+1-f
    if f == 1:
        return max(0, *premiums[1:])
    limit = (2*q*L.denominator-1)//(r*L.denominator+L.numerator)+1
    # An alternative with larger index uses less width. Preserve the
    # required anchor count when discarding dominated alternatives.
    candidates = []
    for j in range(q, 0, -1):
        a = max(0, j-f+1)
        if premiums[j] > 0 and not any(
                a1 <= a and v >= premiums[j] for _, a1, v in candidates):
            candidates.append((j, a, premiums[j]))

    # Process indices in increasing order, so a 1 can occur only first.
    # For lists of the same size retain the maximum per total index
    # and total required number of anchors.
    optimum = 0
    states = {(0, 0): 0}
    for n in range(1, limit+1):
        threshold = (n-2)*q+(n-1)*L
        next_states = {}
        for j, a, v in candidates:
            if n > 1 and j == 1:
                continue
            for (total, used), old in states.items():
                key = (total+j, used+a)
                if key[0] < threshold or key[1] > r:
                    continue
                next_states[key] = max(next_states.get(key, 0), old+v)
        if not next_states:
            break
        optimum = max(optimum, max(next_states.values()))
        states = next_states
    return optimum


def height_test(q, f, L, i, unresolved):
    tau = F(i, 1000)
    l0 = tau-tau**2
    p, U = height_prices(q, f, i)
    if U > S or max(p) > 2*S:
        return set()
    base = (1+2*l0)*(f-1)-q*(1-tau)**2
    head = S*(base+(2*q+2*l0+L)*L)-U*(q+f-1+L)
    if head <= 0:
        return set()
    cost = group_price(q, f, L, [v-U for v in p])
    return {D for D in unresolved if head > (f-D)*cost}


def verify(q, data):
    L = target(q)
    trials, heights = data
    rank = [rank_test(q, L, t) for t in trials]
    stats = Counter()
    failures = []
    # f = 0 uses the elementary rank bound.
    assert 2*q*L > 2
    stats["all anchored"] += 1
    for r in range(q+1):
        f = q+1-r
        # For r = 0, -1 denotes absence of index one, 0 its presence.
        left = {-1, 0} if not r else {0} if r == 1 else set(range(f+1))
        if not r and q in (9, 10):
            two_small(q, L)
            stats["coupled"] += len(left)
            continue
        for test in rank:
            ok = test(r, left)
            stats["rank"] += len(ok)
            left -= ok
            if not left:
                break
        if r >= 3 and left:
            for i in heights:
                ok = height_test(q, f, L, i, left)
                stats["height"] += len(ok)
                left -= ok
                if not left:
                    break
        if left:
            failures.append((q, r, sorted(left)))
    return stats, failures


def main():
    data = json.loads(Path(__file__).with_name("parameters.json").read_text())
    counts, failures = Counter(), []
    for q in range(9, 161):
        stats, failed = verify(q, data[str(q)])
        counts.update(stats)
        if failed:
            print("Uncertified", failed[:4], flush=True)
            failures.extend(failed)
        if q in dict(RANGES):
            print("Through q =", q, dict(counts), flush=True)
    assert not failures, failures[:10]
    assert sum(counts.values()) == sum(4+(q-1)*(q+2)//2 for q in range(9, 161))
    print("PASS:", sum(counts.values()), "integer cases")


if __name__ == "__main__":
    main()

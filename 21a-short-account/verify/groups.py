"""Exact group comparisons for ten through thirteen colours. Python 3.9 or later."""
from fractions import Fraction as F
from math import comb
from itertools import combinations, combinations_with_replacement
from variance import base, check_prices

PARAMS = {
    9: (900, '6219 2901 1277 525 323 505 993 1731 2673'),
    10: (872, '6460 3126 1436 591 282 348 696 1287 2076 3030'),
    11: (844, '6693 3350 1599 669 258 213 441 892 1536 2339 3279'),
    12: (820, '6886 3542 1745 747 254 119 251 591 1116 1797 2610 3539'),
}

GAMMA, TRIPLE = F('0.309'), F('.92')


def data(q):
    ti, ps = PARAMS[q]
    return F(ti, 1000), (F(2),) + tuple(F(int(x), 10000) for x in ps.split())


def widths(q, f, psi, active):
    """Return a bound by number of groups. The rows overcount possibilities."""
    p, v = psi[1:3]
    r = q + 1 - f
    limit = min(q - 1, 1 + (2*q-1)//r)
    ans = [F(0), p if active else v]
    rows = 0
    for g in range(2, limit+1):
        best = F(0)
        for rest in combinations_with_replacement(range(2, q+1), g-int(active)):
            j = (1,) + rest if active else rest
            L = tuple(max(q-i, 2) for i in j)
            w = tuple(max(0, i-f+1) for i in j)
            if sum(L) >= 2*q or sum(w) > r:
                continue
            if sum(max(a,b) for a,b in zip(L,w)) > 2*q:
                continue
            if any(sum(w)-w[a]-w[b] > j[a]+j[b]-2 for a,b in combinations(range(g), 2)):
                continue
            rows += 1
            costs = sorted((psi[i] for i in rest), reverse=True)
            if active:
                h = min(j[1], f-1)
                assert h > 0
                first, second = (costs+[F(0)])[:2]
                val = max(v+first+second, p+first+(1-F(1,h))*second)
            else:
                cap = min(g, max(2, 2*q-(g-1)*r))
                val = sum(costs[:cap])
            best = max(best, val)
        ans.append(best)
    return ans, rows


def check(q):
    t, psi = data(q)
    p, v = psi[1:3]
    assert p >= v == max(psi[2:]) and min(psi[2:]) >= 0
    assert q-3-F('1.19') >= 2*v
    kappa = 2*q-8
    assert kappa > max(GAMMA, TRIPLE, v) and TRIPLE > v
    n = check_prices(q, t, psi, (2,2), GAMMA, TRIPLE)
    B = lambda f: base(q, f, t)
    for f in range(q):
        assert v*(q-1)+p*f-B(f) < kappa-v
    assert B(2) > 0 and B(2)+GAMMA > p
    margins = [B(0) + TRIPLE*(q-1),
               B(1) + TRIPLE,
               B(1) + GAMMA*(q-1) - p,
               B(2) + GAMMA/2 - (p+v),
               B(2) + GAMMA*(q-3) - 2*(p+v)]
    rows = 0
    extra = []
    for f in range(3, q):
        b = B(f)
        all_active = max(2*f-q+1, f-4)
        margins.append(b - f*p - v*all_active)
        mass = v*(q+f-1)+(p-v)*(f-1)
        if mass < b:
            margins.append(b-mass)
            continue
        P0, np = widths(q, f, psi, True)
        U0, nu = widths(q, f, psi, False)
        P, U = max(P0), max(U0)
        rows += np + nu
        assert P >= U
        margins.append(b-(f-1)*P)
        if f == 3:
            margins.append(b+GAMMA*(q+2-F(17,2))-3*P)
        else:
            for d in range(f):
                i = f-d
                direct = d*P+i*U
                if direct < b:
                    margins.append(b-direct)
                    continue
                extra.append((f,d))
                assert d >= 1
                if d >= 2:
                    margins.append(b-(d-2)*P-i*U-2*p)
                margins.append(b-(d-1)*P-(i-1)*U-(p+2*v))
                limit = max(len(P0),len(U0))-1
                gap = max(0, q+f-1-f*limit-comb(i,2))
                margins.append(b+GAMMA*gap-direct)
        print(" f", f, "P", P, "U", U, "lists", np, nu)
    assert min(margins) > 0, (q, margins)
    print("q",q,"patterns",n,"rows",rows,"edge tests",extra,"margin",min(margins))
    return n, rows


if __name__ == '__main__':
    ans = [check(q0) for q0 in PARAMS]
    print("Totals", tuple(map(sum,zip(*ans))))

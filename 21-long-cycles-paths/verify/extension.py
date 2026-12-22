"""Fraction certificates for fourteen through nineteen colours."""
from fractions import Fraction as F
from itertools import combinations
from math import comb
from variance import base, check_prices
from height import local, pure, ten, quadratic

TOP = {13:796, 14:774, 15:756, 16:738, 17:722, 18:706}
TAU = dict(enumerate([822,822,820,816,796,790,778,764,756,742,
                      734,722,714,704,696,686,684], 17))


def parameter(q, f):
    if f <= 3:
        return F('.815')
    if f >= q-2:
        return F(TOP[q], 1000)
    special = {(18,5):786, (18,6):766}
    return F(special.get((q,f), TAU[q+f]), 1000)


def group_bounds(q, f, t, psi):
    p, v, w = psi[1], max(psi[2:]), max(psi[3:])
    r = q + 1 - f
    limit = min(q-1, 1+(2*q-1)//r)
    sqrt2up = F('1.414214')
    assert sqrt2up**2 > 2
    assert (2-t*F('1.414'))**2 <= 2
    # An upper bound for two groups with at least two representatives.
    P = p + max(w, (t*sqrt2up*v + v*v/4)/2)
    U = v
    rows = [0, 0]

    def visit(active, a, L, wts):
        nonlocal P, U
        g = len(a)
        if g >= 2:
            if sum(max(l, b) for l, b in zip(L, wts)) > 2*q:
                return
            if any(sum(wts)-wts[i]-wts[j] > a[i]+a[j]-2
                   for i,j in combinations(range(g),2)):
                return
            rows[active] += 1
            costs = sorted((psi[j] for j in a[active:]), reverse=True)
            if active:
                u, w0 = (costs + [F(0)])[:2]
                P = max(P, v+u+w0+quadratic(t,p-v-w0))
                if g >= 3 and a[1] >= 3:
                    h = min(f-1, a[1])
                    P = max(P, v+u+w0, p+u+(1-F(1,h))*w0)
            else:
                cap = min(g, max(2, 2*q-(g-1)*r))
                U = max(U, sum(costs[:cap]))
        if g == limit:
            return
        for j in range(max(2, a[-1] if g else 2), q+1):
            l1 = max(2, q-j)
            w1 = max(0, j-f+1)
            if sum(L)+l1 < 2*q and sum(wts)+w1 <= r:
                visit(active, a+(j,), L+(l1,), wts+(w1,))

    visit(1, (1,), (q-1,), (0,))
    visit(0, (), (), ())
    return P, U, sum(rows), limit


def small(q, f, t, psi, g, h, B):
    p, v = psi[1], max(psi[2:])
    if f == 0:
        return [B+h*(q-1)], 0
    if f == 1:
        return [B+h, B+g*(q-1)-p], 0
    assert f == 2
    p0, v0 = ten(q, f, t)
    assert p0 <= F('.673') and v0 <= F('.347')
    p0, v0 = F('.673'), F('.347')
    margins = [B, B+g-p, B+g*(q-3)-2*(p+v), B+g*(q+1-11)-p-v,
               B+g-2*v0-quadratic(t,p0-v0)]
    t2 = F('.862')
    B2 = base(q, 2, t2)
    ps, g2, h2, n2 = local(q, 2, t2)
    assert F(2*q-8)-F(q+3,2) > max(g2,h2,max(ps[2:]))
    pp = pure(q, t2)
    assert pp[1] > 0
    W = max([F(0)]+[pp[j]+(3-j)*g2/2 for j in range(2,q+1)])
    margins += [B2-t2**2*max(ps[1:]), B2+2*g2-2*W-quadratic(t2,pp[1]+g2-W)]
    return margins, n2


def missing_three(q, t, B, P, U, p, v, gamma):
    p0, v0 = ten(q, 3, t)
    assert p0 <= F('.673') and v0 <= F('.347')
    p0, v0 = F('.673'), F('.347')
    return [B-P-U, B-P-p, B-p-3*v-max(0,p-2*v),
            B+gamma*max(0,q+2-17)-2*P,
            B-2*(v+v0+quadratic(t,p0-v))]


def pressure(f, p, v, P, U):
    assert f >= 3
    if p-v < v/2:
        return F(0)
    return min(P-p-v/6, U-v, 2*(P-p-v)+min(v,p-v), 3*(P-p-3*v/4))


def check(q):
    # Exactly two anchors, using the variance bound.
    t = parameter(q, q-1)
    p, v = {13:(708,374), 14:(725,391), 15:(738,406), 16:(751,420),
            17:(762,434), 18:(773,445)}[q]
    p, v = F(p,1000), F(v,1000)
    count = check_prices(q, t, (2, p)+(v,)*(q-1), (2,2))
    assert base(q, q-1, t) > (q-1)*(p+v)
    rows, comparisons = 0, []
    extra, directed = [], []
    for f in range(q-1):
        t = parameter(q, f)
        psi, g, h, n = local(q, f, t)
        count += n
        p, v = psi[1], max(psi[2:])
        B = base(q, f, t)
        kappa = 2*q-8-F(q+f+1, 2)
        assert p >= v > 0 and min(g,h) > 0 and kappa > max(v,g,h)
        assert (1-t)**2 < p
        if f <= 2:
            diffs, calls = small(q, f, t, psi, g, h, B)
            count += calls
        else:
            assert h > v and q-6 > 2*p
            assert t >= F('.684') and (2-t*F('1.414'))**2 <= 2
            assert v*(q-1)+p*f-B < kappa-v
            diffs = [B-f*p-v*max(2*f-q+1,f-4)]
            mass = B-v*(q+f-1)-(p-v)*(f-1)
            if mass > 0:
                diffs.append(mass)
            else:
                P,U,num,limit = group_bounds(q,f,t,psi)
                rows += num
                assert P >= U
                if B > (f-1)*P:
                    diffs.append(B-(f-1)*P)
                else:
                    assert f == 3
                    diffs += missing_three(q,t,B,P,U,p,v,g)
                for d in range(f):
                    i = f-d
                    direct = B-d*P-i*U
                    if direct > 0:
                        diffs.append(direct)
                        continue
                    if f == 3:
                        diffs.append(direct+g*max(0,q+2-F(17,2)))
                        continue
                    n0 = q+f-1
                    simple = direct+g*max(0,n0-f*limit-comb(f,2))
                    if simple > 0:
                        diffs.append(simple)
                        continue
                    extra.append((f,d))
                    aa = direct+2*(P-p) if d >= 2 else F(100)
                    ai = direct+P+U-p-2*v+min(p-v,F(v,f-2)) if d else F(100)
                    ii = direct+g*max(0,n0-f*limit-comb(i,2))
                    m0 = min(aa, ai, ii)
                    if m0 <= 0 and i == 1:
                        m0 = direct+pressure(f,p,v,P,U)
                        directed.append((f,d))
                    diffs.append(m0)
        assert min(diffs) > 0, (q,f,diffs)
        comparisons.extend(diffs)
    print('q',q,'patterns',count,'group lists',rows,'pair',extra,'arrows',directed,
          'least slack',min(comparisons),flush=True)
    return count, rows


if __name__ == '__main__':
    results = [check(q0) for q0 in range(13,19)]
    print('Total',tuple(map(sum,zip(*results))))

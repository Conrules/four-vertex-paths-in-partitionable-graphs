"""Rational checks for all q >= 64, including the free-colour lemma."""
from itertools import combinations_with_replacement
from math import comb
from coefficients import F


def constants():
    q, gamma = 64, F(1, 4)
    rho, zmax, bmin = F('1.6')/q, F('.16'), F(7, 8)
    bmax = bmin+gamma/q
    assert rho == F(1, 40) < zmax*zmax
    assert F(3, 8)-4*rho*rho-gamma/q > 0
    assert F('1.6')*((1-F(1, q))/(bmax-F(1, 2))-1)-1 > F(3, 8)
    gap = F(3, 8)-F('1.6')/7+rho+gamma/q*(F('1.6')/bmin**2-1)
    budget = F(21, 64)+rho**2*(2*q-F(3, 2))+gamma*(1+F(1, 2*q))
    assert gap < F('.176') and budget < F('.66')
    assert 2-12*rho > 0 and (1+zmax)**2 < 2
    assert F('6.4') > F('2.52')**2
    assert F('2.52') > max(F('.5')+F('1.6')+2*rho, 2*zmax+F('1.6'))
    for x in (F('1.6')/3, F('1.6')):
        assert 4*x > (F('.927')+x)**2
    assert F(7, 8)+2*rho <= F('.925')
    assert (1+2*zmax)**2/8 < F('.30')
    assert F(1, 4)+5*rho/4 < F('.30')
    t, h = F('.1425'), F('1.7825')
    assert t == rho*(F('2.7')+3) and h == 2-rho*F('8.7')
    assert 4-h*h > 0 and (2*h*t)**2 < 4*(4-h*h)*(4*rho-t*t)
    x = F('1.6')/3
    assert 4*(x+F(1, 4)) > (F('.18')+1+x+2*rho)**2
    assert (2-F('.8'))**2*(x+F(1, 4)) > 1
    assert F(3, 8)-(zmax+rho)/2 > F('.28')
    assert F('.75')-4*rho*rho > F('.74')
    assert F('1.18')*rho+F('.17')*x < F('.13')
    assert F('1.35')*rho*(q-1) > F('.66')
    assert (q+1)*(F('.74')/2-F('.176')) > F('.66')
    assert F('1.6')*F('1.01') > F('.66') and F('1.6')*F('.17') > F('.176')
    assert F(q, q-3) < F('1.05')
    many = F('1.35')/F('1.55')*F('.8')*(1-F(1, q))
    one = F('.37')+F('1.6')*(F('.2')-F('1.05')/q)
    assert many > F('.68') and one > F('.66')
    print("Budget bound", budget, "all-Q coefficient bound", gap)
    print("Lower bounds, zero or one crossing:", many, one)


def bernstein(test, d=6):
    """Coefficients on [0,1] from values at j/d, in exact arithmetic."""
    rows = [[comb(d, k)*F(j, d)**k*(1-F(j, d))**(d-k)
             for k in range(d+1)]+[test(F(j, d))] for j in range(d+1)]
    for j in range(d+1):
        assert rows[j][j]
        rows[j] = [a/rows[j][j] for a in rows[j]]
        for i in range(d+1):
            if i != j:
                rows[i] = [a-rows[i][j]*b for a, b in zip(rows[i], rows[j])]
    return [r[-1] for r in rows]


def corner(z, i, j, high):
    # These are polynomials of degree <= 6 in z. At the middle corner
    # use the common value of the two branches of phi.
    rho = z*z
    theta = (F(1, 2)-2*rho)**2/2
    lam = F(3, 4)-4*rho**2
    c = F(3, 8)-(z+rho)/2
    levels = [0, c, F(1, 2)]
    u, v = levels[i], levels[j]
    penalty = theta*c*((i == 1)+(j == 1))
    value = lam*(F(1, 2)-u-v)+2*u*v-penalty
    if high:
        return value+F('.57')*(u+v)-F('1.6')*u*v-F('.13')
    return value+rho*(F('2.7')*(u+v)-F('17.4')*u*v-F('1.35'))


def corners():
    for i, j in combinations_with_replacement(range(3), 2):
        for high in (True, False):
            coeff = bernstein(lambda x: corner(F('.15812')*x, i, j, high))
            assert F('.15812')**2 > F(1, 40)
            assert min(coeff) >= 0, (i, j, high, coeff)
    print("PASS: all 12 corner polynomials")


if __name__ == "__main__":
    constants()
    corners()

"""Exact local prices and colour totals for the paired-row estimate.
The structural arguments and the trace estimate are in the text.
"""
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise RuntimeError('Run with assertions enabled')

tau = Q(4, 5)
z = tau**2
b = (1-tau)**2
c = 1-z
L = 1+2*tau-2*z
sigma = Q(34, 100)
assert (b, c, L, L+b) == tuple(map(Q, ('.04', '.36', '1.32', '1.36')))


def target(m, k, ell):
    if m == 1:
        return Q('-2') if k+ell == 0 else Q('-.71' if k+ell == 1 else '-.38')
    if m == 2:
        return Q(0) if k+ell == 0 else Q('.24')
    if m == 3:
        return 2*c+Q('.10')
    return Q('1.39') if m == 4 else m*c+Q('.16')


def local_tests():
    count = 0
    for m, k, ell in product(range(1, 6), range(13), range(4)):
        for e in range(k+1):
            a = m-1+k-Q(9, 16)*e-Q(k-e, 32)-(1-sigma)**2*ell
            C = c*m-2-2*(tau-z)-z*k/2+e
            gap = target(m, k, ell) - C - (2-z/2)*ell
            assert gap <= 0 or (a > 0 and (gap+2*sigma*ell)**2 <= 4*z*a), (m, k, ell, e)
            count += 1
    assert -2-2*(tau-z)-z*6+(2-z/2)*4 >= Q('.25')
    assert -2-2*(tau-z) == Q('-2.32')
    for m in range(3, 6):
        assert target(m, 0, 0) >= b+Q('.2')+c+(m-1)*b
    print('Paired rows, exact local prices', count)


def colour_tests():
    p, v, t = map(Q, ('.71', '.38', '.01'))
    assert L-p-v-t >= Q('.08')*2 and L-t >= Q('.08')*14
    assert (Q('.08')-b)*128-Q('.08')-L-t > 0
    assert (L-p-v-t)*(128-1) - L-b*128-t > 0
    assert 8*(128+1) < 9*(128-12)
    assert 2*(128+1) < 5*(Q(128, 2)-12)
    assert 3*(128-12) > 2*(128+1)
    assert 4*(128-12) > 3*(128+1)
    assert 2*(128-12)+64 > 2*(128+1)
    assert Q(9, 4)*(128-12) > 2*(128+1)
    assert Q(7, 4)*(128-12)+64 > 2*(128+1)
    assert Q(3, 4)*(128-12) > 64+1
    D = Q(128-12, 4)
    assert 3*D+24 < 128-11 and 4*D < 128-10 and 128+1-(D+12) >= 3*D
    assert target(4, 0, 0) >= b+3*c+5*b
    assert target(3, 0, 0) >= b+3*5*b
    assert 16*(D-12) > 257 and 3*D+11*(D-12) > 257 and 6*D+5*(D-12) > 257
    assert max(15*b, 11*b+c, 6*b+2*c) == Q('.96')
    assert 6*(L+b-Q('.96'))-L-b-7*t >= 0
    nonempty = p+v+2*b
    assert nonempty == Q('1.17') and c <= v
    assert p+b+2*max(b*2, c+b-Q('.24'))+b <= nonempty
    assert p+b+c+b <= nonempty
    assert p+b+2*b <= nonempty
    empty = max((8-2*j)*b+j*c for j in range(3))
    assert empty == Q('.88')
    with_group = 8*b+2*2*b+2*b
    assert with_group == Q('.56')
    assert 3*(L+b-empty) - L-b - 4*t > 0
    assert L+b-2*with_group-3*t > 0
    assert L+b-empty-8*b-3*t > 0
    assert L+b-nonempty-4*b-3*t >= 0
    assert Q('.2')-4*b-2*t > 0
    assert L+b-nonempty > t
    print('Paired rows, colour bounds', nonempty, empty, with_group)


if __name__ == '__main__':
    local_tests()
    colour_tests()

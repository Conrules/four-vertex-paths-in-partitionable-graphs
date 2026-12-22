"""Section 32. Exact checks for the scalar constants and normalisations."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")


def constant(h, r):
    n_star = max(h + 1, h - 1 + (h + r - 2) // (r - 1))
    return F(comb(n_star, r), n_star - h)


def scalar_tests():
    count = 0
    for h in range(1, 16):
        for r in range(2, h + 2):
            def ratio(n):
                return F(comb(n, r), n - h)

            best = constant(h, r)
            assert best == min(ratio(n) for n in range(h + 1, 256))
            for n in range(h + 1, 256):
                assert (ratio(n + 1) >= ratio(n)) == ((r - 1) * n >= r * (h - 1) + 1)
            if r == 2:
                assert best == 2 * h - 1
            if h == 15 and r <= 4:
                assert best == {2: 29, 3: 220, 4: 969}[r]
            count += 1
    assert count == 120
    print("Scalar parameter pairs", count)


def elementary(b, r):
    return sum(prod(values) for values in combinations(b, r))


def deletion_tests():
    # Samples with fractions, ties, zeros and saturated coordinates.
    checked = 0
    for b in ((F(1), F(0), F(1), F(1, 2), F(3, 4), F(1)),
              (F(1, 9), F(2, 3), F(5, 6), F(1, 8), F(2, 3)),
              (F(1),) * 6):
        for s in range(1, len(b)):
            for d in range(s):
                h = s - d
                smallest = sorted(b)[:len(b) - d]
                for r in range(2, h + 2):
                    bound = constant(h, r) * max(0, sum(b) - s)
                    minimum = elementary(smallest, r)
                    assert minimum >= bound
                    for j in range(d + 1):
                        for row in combinations(b, len(b) - j):
                            assert elementary(row, r) >= minimum
                            checked += 1
                    # Check the Bernoulli identity by summing the sample space.
                    expectation = F(0)
                    for outcome in product((0, 1), repeat=len(smallest)):
                        prob = prod(p if a else 1-p for p, a in zip(smallest, outcome))
                        expectation += comb(sum(outcome), r) * prob
                    assert expectation == minimum
    print("Sample row comparisons under deletion", checked)


def normalisations():
    for z, epsilon, s in ((F(".5476"), F(".01"), 14), (F(".5"), F(".005"), 15)):
        theta = z / 2
        unscaled = epsilon * theta * constant(s, 2)
        assert unscaled == (F(".073926") if s == 14 else F(".03625"))
        if s == 15:
            assert epsilon / theta == F(".02")
            for d, norm, raw in [(0, ".58", ".03625"), (5, ".38", ".02375"),
                                 (10, ".18", ".01125"), (14, ".02", ".00125")]:
                assert epsilon / theta * constant(s-d, 2) == F(norm)
                assert theta**2 * F(norm) == F(raw)
    print("Two-colour normalisations verified for Cases I and II")


if __name__ == "__main__":
    scalar_tests()
    deletion_tests()
    normalisations()

"""Check the incidence and sizes of the order-four affine constructions."""
from collections import Counter
from itertools import combinations, product


if not __debug__:
    raise SystemExit("Run without -O so all assertions are checked.")


def mul(x, y):
    # In the basis 1, omega, use omega^2 = 1 + omega.
    a, b = x & 1, x >> 1
    c, d = y & 1, y >> 1
    return (a*c ^ b*d) + 2*(a*d ^ b*c ^ b*d)


points = list(product(range(4), repeat=2))
lines = {i: [frozenset((x, mul(i, x) ^ b) for x in range(4)) for b in range(4)]
         for i in range(4)}
lines[4] = [frozenset((b, y) for y in range(4)) for b in range(4)]
all_lines = sum(lines.values(), [])
assert len(set(all_lines)) == 20
assert all(len(line) == 4 for line in all_lines)
assert all(sum(p in line for line in lines[i]) == 1 for i in lines for p in points)
assert all(sum(p in line and q in line for line in all_lines) == 1
           for p, q in combinations(points, 2))


def capacity(values, special, remainder):
    # Subtract a from every ordinary cluster. Each line loses exactly 4a.
    return all(sum(values[p] for p in line) + int(i in special) <= remainder
               for i in lines for line in lines[i])


def main():
    oval = {(x, y) for x, y in points if
            (mul(x, x) ^ mul(x, y) ^ mul(2, mul(y, y))) == 1} | {(0, 0)}
    assert len(oval) == 6
    assert max(len(oval & line) for line in all_lines) == 2
    arcs, blockers = 0, 0
    for six in combinations(points, 6):
        sizes = [len(line.intersection(six)) for line in all_lines]
        arcs += int(max(sizes) <= 2)
        blockers += int(min(sizes) > 0)
    assert arcs > 0 and blockers == 0
    print("AG(2,4) has 16 points and 20 lines | six-subsets",
          "arcs", arcs, "blocking sets", blockers)
    print("Norm conic and centre", sorted(oval))
    for r, extra in enumerate([set(), {(0, 0)}, oval,
                               set(points) - (lines[0][0] | lines[1][0])]):
        a = {p: int(p in extra) for p in points}
        assert capacity(a, set(), r)
        slack = 4*r - sum(a.values())
        assert slack == [0, 3, 2, 3][r]
        print("Path (m-1) mod 4 =", r, "R-4m =", -3-slack)
    assert capacity(Counter(), set(lines), 1)
    total = 0
    for i, j in combinations(lines, 2):
        special = set(lines) - {i, j}
        for g, h in product(lines[i], lines[j]):
            a = {p: 1-int(p in g)-int(p in h) for p in points}
            assert capacity(a, special, 3)
            assert sum(a.values()) + len(special) == 11
            total += 1
    assert total == 160
    print("Cycle L=4a+2 -> N=16a+5 | L=4a+4 -> N=16a+11 |",
          total, "choices of two crossing lines checked")


if __name__ == "__main__":
    main()

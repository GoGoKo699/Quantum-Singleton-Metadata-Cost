#!/usr/bin/env python3
"""Exact finite certificate for arbitrary qubit decision effects.

The continuous reduction and the conditional-variance argument are in
science/decagon_optimum.md. Indices are zero-based. Each pattern chooses
one of three matchings per active vertex, with 3 denoting an inactive
vertex. This script uses fractions and pairs representing x + y sqrt(5).
"""
from fractions import Fraction as F
from itertools import combinations, permutations, product

if not __debug__:
    raise RuntimeError("Run without -O to enable exact assertions.")

EDGES = list(combinations(range(5), 2))
MATCHINGS = []
D = []
for vertex in range(5):
    a, b, c, d = sorted(set(range(5)) - {vertex})
    pairs = [[(a, b), (c, d)], [(a, c), (b, d)], [(a, d), (b, c)]]
    MATCHINGS.append(pairs)
    D.append([tuple(int(vertex in e) - int(e in pair) for e in EDGES) for pair in pairs])

GOLDEN = (0, 0, 1, 1, 2)
# Vertex diagonal weights p_v in thousandths, skipping inactive vertices.
PRICES = {
    (0, 0, 0, 3, 3): [3313, 3313, 3313],
    (0, 0, 1, 3, 3): [3788, 3788, 4351],
    (0, 0, 3, 0, 3): [3518, 3518, 4037],
    (0, 0, 3, 1, 3): [3545, 3205, 3545],
    (0, 1, 2, 3, 3): [3653, 3832, 3832],
    (0, 1, 3, 3, 1): [3733, 3733, 3733],
    (0, 0, 0, 0, 0): [3579, 3579, 2972, 3579, 3579],
    (0, 0, 0, 0, 1): [3195, 3399, 3399, 4239, 4239],
    (0, 0, 0, 0, 3): [3313, 3313, 3170, 3901],
    (0, 0, 1, 0, 0): [3579, 3579, 3941, 3579, 3579],
    (0, 0, 1, 0, 1): [3768, 3586, 4134, 4134, 3768],
    (0, 0, 1, 0, 2): [3738, 3817, 3817, 4118, 3738],
    (0, 0, 1, 0, 3): [4037, 3938, 3832, 3617],
    (0, 0, 1, 1, 3): [4235, 3402, 4235, 3402],
    (0, 0, 1, 2, 3): [3611, 3722, 4459, 3313],
    (0, 0, 3, 0, 0): [3579, 3579, 3579, 3579],
    (0, 1, 2, 1, 0): [3634, 3634, 3634, 3634, 3634],
    (0, 1, 2, 1, 3): [3832, 3832, 3832, 3832],
}

def edge_weights(k):
    """Weights d_e in thousandths. Golden rounding is only for differences."""
    if k == (0, 0, 1, 0, 1):
        return [2125, 2127, 1923, 1569, 1786, 1786, 2125, 1638, 1923, 2127]
    return [
        (1618, 1927, 2236, 2236)[sum(D[v][j][e] == -1 for v, j in enumerate(k) if j != 3)]
        for e in range(10)
    ]


def check_positive(matrix):
    """Rational elimination on a symmetric matrix with positive pivots."""
    assert matrix == [list(row) for row in zip(*matrix)]
    for k, row in enumerate(matrix):
        assert row[k] > 0
        for i in range(k + 1, len(matrix)):
            for j in range(k + 1, len(matrix)):
                matrix[i][j] -= matrix[i][k] * row[j] / row[k]


def check_representative(k, weights, d):
    rows = [D[v][j] for v, j in enumerate(k) if j != 3]
    h = len(rows)
    assert h == len(weights) and min(weights) > 0
    assert max(weights) <= (4240 if h == 5 else 4460)
    assert 0 < min(d) <= max(d) <= 2236
    assert sum(weights) + sum(d) <= {3: 29964, 4: 34080, 5: 38520}[h]
    matrix = []
    for i, left in enumerate(rows):
        row = []
        for j, right in enumerate(rows):
            diag = F(weights[i], 1000) if i == j else F(0)
            row.append(diag - sum(F(1000 * a * b, c) for a, b, c in zip(left, right, d)))
        matrix.append(row)
    check_positive(matrix)


def expand_patterns():
    table = {}
    for k in [*PRICES, GOLDEN]:
        d = edge_weights(k)
        if k != GOLDEN:
            check_representative(k, PRICES[k], d)
        for perm in permutations(range(5)):
            pattern = [3] * 5
            edge_order = [EDGES.index(tuple(sorted((perm[a], perm[b])))) for a, b in EDGES]
            for v, j in enumerate(k):
                if j == 3:
                    continue
                new_match = sorted(tuple(sorted((perm[a], perm[b]))) for a, b in MATCHINGS[v][j])
                new_j = MATCHINGS[perm[v]].index(new_match)
                pattern[perm[v]] = new_j
                assert [D[perm[v]][new_j][i] for i in edge_order] == list(D[v][j])
            moved = [0] * 10
            for i, new_i in enumerate(edge_order):
                moved[new_i] = d[i]
            # Confirm that symmetries give the same edge weights on overlaps.
            entry = (moved, int(k == GOLDEN))
            assert table.setdefault(tuple(pattern), entry) == entry
    assert set(table) == {k for k in product(range(4), repeat=5) if k.count(3) <= 2}
    assert sum(golden for _, golden in table.values()) == 12
    return table


def check_neighbors(table):
    count = 0
    for k, (d, err) in table.items():
        for v, j in enumerate(k):
            for new_j in range(j + 1, 3):
                other = list(k)
                other[v] = new_j
                d2, err2 = table[tuple(other)]
                assert err + err2 <= 1
                # Each rounded golden weight is within one thousandth.
                dif = [abs(x - y) + err + err2 for x, y in zip(d, d2)]
                a = F(sum(dif[e] for e in range(10) if D[v][j][e] == 1), 1000)
                c = F(sum(dif[e] for e in range(10) if D[v][j][e] != D[v][new_j][e]), 1000)
                kappa = F(16, 5) if 3 not in k else F(7, 2)
                assert a * a <= (4 - kappa) * (4 - 2 * c), (k, v, new_j, a, c)
                count += 1
    assert count == 3645
    print(f"Unrestricted effects verified on {len(table)} patterns and {count} neighboring pairs.")


def q(x=0, y=0):
    return F(x), F(y)


def plus(*terms):
    return tuple(sum(t) for t in zip(*terms))


def mul(x, y):
    return (x[0] * y[0] + 5 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def scale(a, x):
    return mul(q(a), x)


def check_golden():
    rows = [D[v][j] for v, j in enumerate(GOLDEN)]
    order = [0, 1, 3, 2, 4]
    prices = edge_weights(GOLDEN)
    assert prices.count(1618) == prices.count(2236) == 5
    for e, price in enumerate(prices):
        assert sum(row[e] == -1 for row in rows) == (0 if price == 1618 else 2)
    b = q(F(1, 4), F(3, 4))
    d = [q(F(1, 2), F(1, 2)) if p == 1618 else q(0, 1) for p in prices]
    inv = [q(-F(1, 2), F(1, 2)) if p == 1618 else q(0, F(1, 5)) for p in prices]
    assert plus(*d) == scale(10, b)
    assert all(mul(a, z) == q(1) for a, z in zip(d, inv))
    # N is the exact gap times the complement of the first harmonic projector.
    cos36 = q(F(1, 4), F(1, 4))
    cos72 = q(-F(1, 4), F(1, 4))
    cos144 = scale(-1, cos36)
    cosines = [q(1), cos72, cos144, cos144, cos72]
    gram = [[cosines[(order.index(i) - order.index(j)) % 5]
             for j in range(5)] for i in range(5)]
    gap = q(F(5, 2), -F(1, 2))
    for i, j in product(range(5), repeat=2):
        left = plus(*[mul(gram[i][h], gram[h][j]) for h in range(5)])
        assert left == scale(F(5, 2), gram[i][j])
        diag = scale(2 * int(i == j), b)
        slack = plus(diag, *[scale(-rows[i][e] * rows[j][e], inv[e]) for e in range(10)])
        projector = plus(q(int(i == j)), scale(-F(2, 5), gram[i][j]))
        assert slack == mul(gap, projector)

    # Equality fixes the Gram matrix. Verify the *assignment* by finding a
    # site permutation relating it to the ten directions in the construction.
    angles = [0, 3, 1, 4, 6, 9, 7, 2, 5, 8]
    half = [q(1), cos36, cos72, scale(-1, cos72), cos144, q(-1)]
    full = half + half[-2:0:-1]
    target = [[full[(a - b) % 10] for b in angles] for a in angles]
    flags = [[None] * 10 for _ in range(10)]
    for i, j in product(range(10), repeat=2):
        inner = plus(*[scale(rows[v][i] * rows[w][j], gram[v][w])
                       for v, w in product(range(5), repeat=2)])
        flags[i][j] = mul(inner, mul(inv[i], inv[j]))
    for perm in permutations(range(5)):
        index = [EDGES.index(tuple(sorted((perm[a], perm[b])))) for a, b in EDGES]
        if all(flags[i][j] == target[index[i]][index[j]] for i, j in product(range(10), repeat=2)):
            break
    else:
        raise AssertionError("The equality pattern failed the decagon assignment test.")
    print("Golden kernel and the ten labeled decagon directions verified exactly.")


def check_endpoints():
    lo, hi = F(223606, 100000), F(223607, 100000)
    assert lo**2 < 5 < hi**2
    assert F(2236, 1000) < lo < hi < F(2237, 1000)
    assert F(1618, 1000) < (1 + lo) / 2 < (1 + hi) / 2 < F(1619, 1000)
    b_lower = (1 + 3 * lo) / 4
    assert (1 + 3 * hi) / 2 < F(424, 100)
    threshold_upper = F(9, 5) / b_lower
    assert threshold_upper < F(9341, 10000) and 5 * b_lower - 5 > F(4635, 1000)
    for h, cap in [(3, F(7491, 1000)), (4, F(852, 100)), (5, F(963, 100))]:
        assert cap * threshold_upper - h < 4 and cap - h < 5 * b_lower - 5
    for p, kappa in [(F(424, 100), F(16, 5)), (F(446, 100), F(7, 2))]:
        assert p * F(111, 100) - 2 * kappa / hi < 2
    for retention, limit in [(F(1), F(4635, 1000)), (F(9341, 10000), F(4))]:
        for h in range(3):
            assert retention**2 * 20 * h < (limit + h)**2
        for h in [3, 4, 5]:
            for e in [F(11, 100), F(1, 2)]:
                assert retention**2 * (20*h - 40*e + 80*e**2) < (limit + h + 2*e)**2
    # Independent score normalization including the zero syndrome.
    assert F(55 + 15 * F(9, 5), 160) == F(41, 80)
    assert scale(F(1, 160), plus(q(55), scale(15, q(F(1, 4), F(3, 4))))) == q(F(47, 128), F(9, 128))
    print("Retention threshold, spectral endpoints and all-trial scores verified.")


if __name__ == "__main__":
    check_endpoints()
    check_golden()
    check_neighbors(expand_patterns())

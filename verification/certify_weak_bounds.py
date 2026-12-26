"""Exact checks for the two endpoint neighborhoods in weak_bounds.md.

Standard library only. The positive matrix and variation certificates used
as inputs are checked separately in certify_decagon_optimum.py.
"""
from fractions import Fraction as F
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("Use ordinary Python so that the exact assertions run.")

V = range(5)
EDGES = list(combinations(V, 2))
LABELS = []
for vertex in V:
    a, b, c, d = [v for v in V if v != vertex]
    pairs = [[(a, b), (c, d)], [(a, c), (b, d)], [(a, d), (b, c)]]
    LABELS.append([tuple(i for i, e in enumerate(EDGES) if vertex in e)] +
                  [tuple(EDGES.index(e) for e in pair) for pair in pairs])
for row in LABELS:
    assert list(map(len, row)) == [4, 2, 2, 2]
    assert sorted(e for group in row for e in group) == list(range(10))


def golden_completions():
    """Only even edge multiplicities can occur in a golden pattern."""
    even = []
    for choices in product((1, 2, 3), repeat=5):
        used = [e for v in V for e in LABELS[v][choices[v]]]
        if all(used.count(i) % 2 == 0 for i in range(10)):
            even.append(choices)
    assert len(even) == 12
    for v in V:
        partial = {k[:v] + k[v + 1:] for k in even}
        assert len(partial) == len(even)
    print("12 even patterns, at most one completion at each vertex.")


def classical_graph():
    policies = list(product(range(4), repeat=5))
    rewards = {k: tuple(sum(i in LABELS[v][k[v]] for v in V)
                        for i in range(10)) for k in policies}
    # Optimize each ordered pair by assigning every edge to its better policy.
    neighbors = {k: set() for k in policies}
    for x, y in combinations(policies, 2):
        score = sum(map(max, rewards[x], rewards[y]))
        assert score <= 24
        if score == 24:
            neighbors[x].add(y)
            neighbors[y].add(x)
    assert max(map(sum, rewards.values())) == 20
    optimal = {(x, y) for x in policies for y in neighbors[x]}
    assert len(optimal) == 360
    assert sum(bool(row) for row in neighbors.values()) == 165
    assert all(neighbors[x].isdisjoint(neighbors[y]) for x, y in optimal)

    # Reverse the optimization. Fix a bit assignment and find all best labels.
    seen = set()
    counts = {}
    assignments = 0
    for bits in product((0, 1), repeat=10):
        choices = []
        score = 0
        for bit in (0, 1):
            for row in LABELS:
                wins = [sum(bits[e] == bit for e in group) for group in row]
                best = max(wins)
                choices.append([j for j, w in enumerate(wins) if w == best])
                score += best
        assert score <= 24
        if score != 24:
            continue
        assignments += 1
        ties = [i for i, js in enumerate(choices) if len(js) > 1]
        assert len({i % 5 for i in ties}) == 1
        for joint in product(*choices):
            x, y = joint[:5], joint[5:]
            assert (x, y) not in seen
            seen.add((x, y))
            gaps = [(a - b) * (1 - 2 * bit)
                    for a, b, bit in zip(rewards[x], rewards[y], bits)]
            assert min(gaps) >= 1 and sum(gaps) >= 14
            key = len(ties), sum(gaps), min(gaps)
            counts[key] = counts.get(key, 0) + 1
    assert assignments == 120 and seen == optimal
    assert counts == {(1, 14, 1): 120, (2, 16, 1): 60,
                      (2, 18, 1): 120, (2, 20, 2): 60}
    print("120 optimal bit assignments, 360 ordered policy pairs, no triangle.")
    print("Counts by tied rows, total gap and minimum gap:", sorted(counts.items()))


def arithmetic():
    lo, hi = F(934069, 10**6), F(934070, 10**6)
    # lambda = 36 / (5 + 15 sqrt(5))
    assert 36 > 5 * hi
    assert (36 - 5 * lo)**2 > 1125 * lo**2
    assert (36 - 5 * hi)**2 < 1125 * hi**2
    root_upper = F(2237, 1000)
    assert root_upper**2 > 5
    margin, slope = F(28, 10000), F(5, 1000)
    cut = F(11, 100)
    # Small excess. Constants are in the direct certificate, h = 5 excludes
    # the golden patterns for the first (value) check only.
    for h, bound, price, kappa in [(3, 7491, 4460, F(7, 2)),
                                    (4, 8520, 4460, F(7, 2)),
                                    (5, 9630, 4240, F(16, 5))]:
        assert 4 + h - hi * F(bound, 1000) > margin
        cost = (1 + cut) * F(price, 1000) - 2 * kappa / root_upper
        assert cost > 0 and 2 - hi * cost > slope
    # For h <= 2 use the flat square-root bound; otherwise convexity gives
    # the endpoints cut and 1/2, and a decreasing tail after 1/2.
    for h in range(6):
        points = [F(0)] if h <= 2 else [cut, F(1, 2)]
        for excess in points:
            radicand = 20 * h - 40 * excess + 80 * excess**2
            limit = 4 + h + (2 - slope) * excess - margin
            assert limit > 0 and limit**2 > hi**2 * radicand
    t = F(1, 1000)
    assert (1 - lo) * 8 * t / (1 - t**2) < margin / 5
    assert (1 - lo) * 8 * t / (1 + t) < slope
    print("Direct slack and both weak-record coefficients verified at t = 1/1000.")

    eps, d = F(1, 500), F(21, 25)
    assert (1 + hi) / (1 - hi) < 30
    assert 400 * hi**2 * eps < d**2 * (1 - eps)
    assert 12 * hi**2 < F(21, 2)
    assert 1 - d - 6 * eps > 0 and 1 - 121 * eps > 0
    assert F(7, 2) - 84 * eps > 0
    assert (1 - 121 * eps) * d * (1 - d - 6 * eps) > eps * (F(21, 2) + 32 * d)
    print("Strong-record bounds verified for 0 < epsilon <= 1/500.")


if __name__ == "__main__":
    golden_completions()
    classical_graph()
    arithmetic()

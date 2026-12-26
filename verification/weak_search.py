#!/usr/bin/env python3
"""Search the five-qubit delayed-flag game using weak Z measurements.

Run with Python 3 and NumPy. At fixed messages, every branch and vertex
gets its own four-class qubit discrimination problem. Primal POVMs and dual
bounds are checked numerically on every iteration. At fixed POVMs, every
message is optimized by aligning it with its own linear reward vector.

This alternating optimization gives feasible scores up to roundoff. It does
not certify a global optimum over messages, strengths or instruments.
"""

import argparse
from itertools import combinations, product

import numpy as np


SHRINK = 36 / (5 * (1 + 3 * np.sqrt(5)))
EDGES = tuple(combinations(range(5), 2))
TOL = 2e-7


def require(condition, message):
    if not np.all(condition):
        raise ArithmeticError(message)


def partitions():
    """Enumerate 160 Pauli cases. Group by syndrome and logical commutators."""
    generators = ("XZZXI", "IXZZX", "XIXZZ", "ZXIXZ")
    table = np.full((16, 10), -1, dtype=int)

    def anticommutes(a, b):
        return a != b and "I" not in (a, b)

    for edge, (i, j) in enumerate(EDGES):
        for a, b in product("IXYZ", repeat=2):
            syndrome = sum((anticommutes(a, g[i]) ^ anticommutes(b, g[j])) << k
                           for k, g in enumerate(generators))
            # A fixed correction just permutes the four labels per syndrome.
            label = sum((anticommutes(a, p) ^ anticommutes(b, p)) << k
                        for k, p in enumerate("XZ"))
            require(table[syndrome, edge] == -1, "duplicate syndrome")
            table[syndrome, edge] = label
    require(table[0] == 0, "zero syndrome")
    classes = (table[1:, None, :] == np.arange(4)[None, :, None]).astype(float)
    ordered = [sorted(v, key=lambda row: (-row.sum(), np.argmax(row)))
               for v in classes]
    groups, counts = np.unique(ordered, axis=0, return_counts=True)
    require(len(groups) == 5 and np.all(counts == 3), "syndrome multiplicities")
    require(groups.sum(axis=-1) == [4, 2, 2, 2], "class sizes")
    return groups


GROUPS = partitions()
I, J = np.triu_indices(4, k=1)
SUM = np.eye(4)[I] + np.eye(4)[J]
DIFF = np.eye(4)[I] - np.eye(4)[J]


def length(x):
    return np.linalg.norm(x, axis=-1, keepdims=True)


def unit(x):
    return x / np.maximum(length(x), 1e-15)


def discriminate(ensemble):
    """Solve batches of four unnormalized qubit states (w I + v·sigma)/2.

    The dual is min_z max_i(w_i + |v_i - z|). Try deterministic and binary
    POVMs first, retaining them only when they attain a feasible dual. For
    supports of size 3 or 4 the center lies in the convex hull of the active
    v_i. Subtracting squared distance equations makes z-v_0 affine in
    r = score-w_0. The final length equation is quadratic. Barycentric
    weights times the corresponding distances give the POVM weights.
    """
    y = ensemble.reshape(-1, 4, 4)
    w, v = y[:, :, :1], y[:, :, 1:]
    binary = (SUM @ w + length(DIFF @ v)) / 2
    values = np.concatenate((w, binary), axis=1)[:, :, 0]
    k = values.argmax(axis=1)
    rows = np.arange(len(y))
    score = values[rows, k].copy()
    effects = np.zeros_like(y)
    effects[:, :, 0] = np.vstack((np.eye(4), SUM / 2))[k]
    axes = unit((DIFF @ v)[rows, np.maximum(k - 4, 0)])
    effects[:, :, 1:] = np.vstack((np.zeros((4, 4)), DIFF / 2))[k, :, None] * axes[:, None]
    first = effects[:, :, 0].argmax(axis=1)
    center = v[rows, first] - ((score[:, None] - w[rows, first])
                               * 2 * effects[rows, first, 1:])
    done = np.max(w + length(v - center[:, None]), axis=(1, 2)) <= score + 1e-9
    for size in (3, 4):
        for active in combinations(range(4), size):
            ids = np.flatnonzero(~done)
            if not len(ids):
                break
            weights, points = w[ids][:, active], v[ids][:, active]
            delta = points[:, 1:] - points[:, :1]
            diff = weights[:, 1:] - weights[:, :1]
            inv = np.linalg.pinv(delta)
            rhs = (length(delta)**2 - diff**2) / 2
            p, q = inv @ rhs, inv @ diff
            a = 1 - (q*q).sum(axis=1)
            b = (p*q).sum(axis=1)
            c = (p*p).sum(axis=1)
            root = np.sqrt(np.maximum(0, b*b + a*c))
            r = np.where(b <= 0, c / np.maximum(root-b, 1e-15),
                         (b+root) / np.maximum(a, 1e-15))
            offset = p + q * r[:, None]
            z = points[:, 0] + offset[:, :, 0]
            bound = weights[:, 0] + r
            beta = inv.transpose(0, 2, 1) @ offset
            beta = np.concatenate((1-beta.sum(axis=1, keepdims=True), beta), axis=1)
            ok = (beta.min(axis=(1, 2)) >= -1e-9)
            ok &= (w[ids] + length(v[ids] - z[:, None]) <= bound[:, None] + 1e-8).all(axis=(1, 2))
            if not ok.any():
                continue
            ids = ids[ok]
            prob = beta[ok] * (bound[ok, None] - weights[ok])
            prob /= prob.sum(axis=1, keepdims=True)
            dirs = unit(points[ok] - z[ok, None])
            effects[ids] = 0
            effects[ids[:, None], active] = prob * np.concatenate((np.ones_like(prob), dirs), axis=2)
            center[ids], score[ids], done[ids] = z[ok], bound[ok, 0], True

    require(done, "no certified discrimination solution")
    require(effects[:, :, 0:1] + TOL >= length(effects[:, :, 1:]), "POVM positivity")
    require(np.abs(effects.sum(axis=1) - [1, 0, 0, 0]) < TOL, "POVM completeness")
    require(w + length(v - center[:, None]) <= score[:, None, None] + TOL, "dual feasibility")
    require(np.abs((effects * y).sum(axis=(1, 2)) - score) < TOL, "primal-dual gap")
    return effects.reshape(ensemble.shape)


def filters(t):
    """Matrices on row vectors (1, x, y, z), including branch probabilities."""
    result = np.zeros((2, 4, 4))
    s = np.sqrt(1 - t*t)
    result[:, range(4), range(4)] = [1, s, s, 1]
    result[:, 0, 3] = result[:, 3, 0] = [-t, t]
    result[:, :, 1:] *= SHRINK
    return result / 2


def search(t, initial, steps):
    """Optimize the ten messages separately for every start at this strength."""
    states = initial.copy()
    maps = filters(t)
    previous = 0
    for step in range(steps + 1):
        inputs = np.concatenate((np.ones_like(states[:, :, :1]), states), axis=2)
        outputs = inputs[:, None] @ maps
        ensemble = GROUPS[None, None] @ outputs[:, :, None]
        povm = discriminate(ensemble)
        scores = (povm * ensemble).sum(axis=(1, 2, 3, 4))
        require(scores >= previous - TOL, "nonmonotone update")
        previous = scores
        if step < steps:
            rewards = (GROUPS.transpose(0, 2, 1)[None, None] @ povm).sum(axis=2)
            gradient = (rewards @ maps.transpose(0, 2, 1)).sum(axis=1)[:, :, 1:]
            states = np.where(length(gradient) > 1e-14, unit(gradient), states)
    return scores


def four_outcome_check():
    """At one vertex use three north stars, one south and three tilted trines."""
    states = np.zeros((10, 3))
    star = np.flatnonzero(GROUPS[0, 0])
    states[star, 2] = [1, 1, 1, -1]
    for j, matching in enumerate(GROUPS[0, 1:]):
        angle = 2 * np.pi * j / 3
        states[matching > 0] = np.array([np.sqrt(3)*np.cos(angle),
                                         np.sqrt(3)*np.sin(angle), -1]) / 2
    ensemble = GROUPS[0] @ np.column_stack((np.ones(10), SHRINK * states))
    povm = discriminate(ensemble)
    value = (povm * ensemble).sum()
    binary = 3 + np.sqrt(3) * SHRINK
    require(np.all(povm[:, 0] > 0.01) and value > binary + 0.01, "four-outcome test")
    print(f"Single vertex, four outcomes {value:.9f}, best binary {binary:.9f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=730127)
    parser.add_argument("--starts", type=int, default=32, help="additional random starts")
    parser.add_argument("--steps", type=int, default=30, help="alternating updates")
    parser.add_argument("--grid", type=int, default=10, help="intervals between 0 and 1")
    args = parser.parse_args()
    if args.starts < 1 or args.steps < 0 or args.grid < 1:
        parser.error("positive starts and grid, nonnegative steps required")
    rng = np.random.default_rng(args.seed)
    four_outcome_check()
    angles = np.pi * np.array([0, 3, 1, 4, 6, 9, 7, 2, 5, 8]) / 5
    decagon = np.column_stack((np.cos(angles), np.zeros(10), np.sin(angles)))
    classical = np.zeros((10, 3))
    classical[:, 2] = [1]*5 + [-1]*5
    random = unit(rng.normal(size=(args.starts, 10, 3)))
    initial = np.concatenate(([decagon, classical], random))
    require(abs(search(0, initial[:1], 0)[0] - 24) < TOL, "direct baseline")
    require(abs(search(1, initial[1:2], 0)[0] - 24) < TOL, "classical baseline")
    print(f"Seed {args.seed}, {args.starts} random and 2 structured starts, {args.steps} updates")
    print("       t      best score       fidelity    random score")
    for t in np.linspace(0, 1, args.grid + 1):
        scores = search(t, initial, args.steps)
        best = scores.max()
        print(f"{t:8.5f}   {best:13.9f}   {(10 + 3*best)/160:12.9f}   {scores[2:].max():13.9f}")
    print("Numerical lower bounds only. The message search can miss a better strategy.")


if __name__ == "__main__":
    main()

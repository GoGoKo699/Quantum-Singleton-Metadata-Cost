#!/usr/bin/env python3
"""Exact finite matrix identities used by the global 17/32 flag bound.

Standard library only.  D is formed from all 15 rows (site, light matching)
on the ten lexicographically ordered pairs.  P averages the three rows of
each site, H is the vertex-edge incidence matrix of K5.  See accompanying
proof for the inequalities that use these identities.
"""
from itertools import combinations
from fractions import Fraction as F


def tr(a):
    return [list(r) for r in zip(*a)]


def mul(a, b):
    bt = tr(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in bt] for row in a]


def combine(a, b, alpha=1, beta=1):
    return [[alpha*x+beta*y for x, y in zip(r, s)] for r, s in zip(a, b)]


def scale(a, alpha):
    return [[alpha*x for x in r] for r in a]


pairs = list(combinations(range(5), 2))
H = [[int(i in e) for e in pairs] for i in range(5)]
D = []
for i in range(5):
    others = [j for j in range(5) if j != i]
    a, b, c, d = others
    for matching in [((a,b),(c,d)), ((a,c),(b,d)), ((a,d),(b,c))]:
        D.append([int(i in e)-int(e in matching) for e in pairs])
P = [[F(1,3) if i//3==j//3 else 0 for j in range(15)] for i in range(15)]
J = [[1]*10 for _ in range(10)]
I = [[int(i==j) for j in range(10)] for i in range(10)]
HH = mul(tr(H), H)
assert mul(tr(D), D) == combine(combine(I, HH, 4, 4), J, 1, -3)
DPD = mul(tr(D), mul(P,D))
assert DPD == combine(HH, J, F(16,3), F(-11,3))
assert mul(P,P) == P and tr(P)==P
Q = scale(combine(mul(tr(D),D), DPD, 1, -1),F(1,4))
assert mul(Q,Q)==Q and tr(Q)==Q
assert sum(Q[i][i] for i in range(10))==5
A = [scale(D[3*i:3*i+3], F(1,3)) for i in range(5)]
A = [[sum(row[j] for row in block) for j in range(10)] for block in A]
assert mul(A,tr(A))==[[F(16*int(i==j)-2,3) for j in range(5)] for i in range(5)]
Delta = combine(D, mul(P,D), 1, -1)
assert mul(A,tr(Delta))==[[0]*15 for _ in range(5)]
assert mul(tr(Delta),Delta)==scale(Q,4)
print("Exact global-bound matrix checks passed: D^T D, D^T P D,")
print("rank-5 orthogonal projector Q, row-mean Gram and orthogonality.")
for k in range(6):
    # 20-k+sqrt(20*k) <= 25 iff 20*k <= (5+k)^2.
    assert 20*k <= (5+k)**2
assert F(10+3*25,160)==F(17,32)
print("All-active-count upper bounds imply F_ent <= 17/32.")

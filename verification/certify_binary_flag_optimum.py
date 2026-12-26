"""Exact global binary-POVM certificate, K5 flag discrimination model.
All arithmetic is exact (rational plus Q(sqrt(5)) for the golden orbit).

For each vertex v and each of its three matchings j on the four remaining
vertices let C[v,j,e]=+1 on the star, -1 on the two matched edges, 0 otherwise.
For qubit flags with Bloch vectors r_e (norm <=1), a binary decision between
star and j by the Helstrom rule has unnormalized success

    t_v = max(4, 3 + ||sum_e C[v,j,e] r_e||/2).

All other binary decisions contribute at most the star-only t_v=4.
Define a choice pattern k with exactly one matching for each of h active
vertices; option 3 means no improvement (star only). Then

    sum_v t_v <= 20-h + 1/2 * sum_active ||sum_e C[v,k_v,e]r_e||.

Write the last norm sum as max_{unit u_v} sum_e r_e dot (C^T u)_e.
For any d_e>0 and diag(y)-C diag(1/d) C^T PSD, use
||w|| <= (d+||w||^2/d)/2 and ||u_v||=1 to obtain the bound

    sum_v t_v - 20 <= -h + (sum_e d_e + sum_v y_v)/4.

Exactly 4^5=1024 choice patterns reduce by vertex permutations to the
23 disjoint orbits verified below. Rational certificate inputs d,y are
given in thousandths. The golden orbit attains increment
(-15+15 sqrt(5))/4, using the equatorial decagon flags from the problem.
Each of five nonzero-syndrome vertex partitions occurs three times;
the zero syndrome contributes 10. Thus F=(10+3 sum_v t_v)/160 and
global binary F=(47+9 sqrt(5))/128. This does NOT certify the global
optimum of arbitrary 3- or 4-outcome POVMs.
"""
from fractions import Fraction as F
from itertools import combinations, permutations, product

CERTIFICATES = [
    ((0, 0, 0, 0, 0), 15, [2211, 2007, 1231, 1231, 2007, 1231, 1231, 2007, 2007, 2211], [3624, 3624, 2903, 3624, 3624]),
    ((0, 0, 0, 0, 1), 60, [2396, 2396, 1366, 1366, 2025, 1614, 1698, 1698, 1614, 2157], [3290, 3199, 3199, 4332, 4332]),
    ((0, 0, 0, 0, 3), 60, [2107, 2067, 1071, 1000, 2067, 1071, 1000, 1415, 1415, 2107], [3875, 3875, 3337, 4251]),
    ((0, 0, 0, 3, 3), 10, [1733, 1733, 1000, 1000, 1733, 1000, 1000, 1000, 1000, 1733], [4315, 4315, 4315]),
    ((0, 0, 1, 0, 0), 30, [2265, 1725, 1863, 1649, 1725, 1649, 1863, 1725, 1725, 2265], [3538, 3538, 4325, 3538, 3538]),
    ((0, 0, 1, 0, 1), 60, [2461, 1942, 1916, 1486, 1546, 1546, 2461, 1673, 1916, 1942], [3850, 3268, 3973, 3973, 3850]),
    ((0, 0, 1, 0, 2), 60, [2264, 1790, 2047, 1802, 2084, 1511, 1790, 1511, 2264, 2047], [3647, 3965, 3965, 3910, 3647]),
    ((0, 0, 1, 0, 3), 120, [2144, 1687, 1806, 1000, 1448, 1464, 1896, 1323, 1501, 2144], [4309, 3664, 4591, 3868]),
    ((0, 0, 1, 1, 3), 60, [1682, 2015, 1602, 1000, 1602, 1626, 2155, 1682, 1000, 2155], [4725, 3543, 4725, 3543]),
    ((0, 0, 1, 2, 3), 120, [1780, 1429, 2151, 1474, 1775, 1234, 1946, 1335, 1001, 2195], [3554, 4097, 4867, 3818]),
    ((0, 0, 1, 3, 3), 60, [1751, 1392, 1937, 1000, 1392, 1000, 1937, 1001, 1001, 1751], [4397, 4397, 5380]),
    ((0, 0, 3, 0, 0), 15, [2022, 1726, 1221, 1221, 1726, 1221, 1221, 1726, 1726, 2022], [3962, 3962, 3962, 3962]),
    ((0, 0, 3, 0, 3), 60, [1921, 1776, 1039, 1000, 1776, 1039, 1000, 1000, 1000, 1921], [4221, 4221, 5044]),
    ((0, 0, 3, 1, 3), 60, [1415, 2000, 1001, 1000, 1415, 1415, 1415, 1000, 2000], [4420, 3834, 4420]),
    ((0, 0, 3, 3, 3), 30, [1415, 1415, 1000, 1000, 1415, 1000, 1000, 1415], [4834, 4834]),
    ((0, 1, 2, 1, 0), 6, [1871, 1871, 1871, 1871, 1871, 1871, 1871, 1871, 1871, 1871], [3747, 3747, 3747, 3747, 3747]),
    ((0, 1, 2, 1, 3), 30, [1522, 1640, 1640, 1777, 1640, 1640, 1777, 1522, 1777, 1777], [4182, 4182, 4182, 4182]),
    ((0, 1, 2, 3, 3), 60, [1145, 1145, 1641, 1641, 1691, 1878, 1000, 1000, 1878, 1000], [4790, 4620, 4620]),
    ((0, 1, 3, 3, 1), 20, [1001, 1733, 1733, 1000, 1733, 1733, 1000, 1733, 1733], [4470, 4470, 4470]),
    ((0, 1, 3, 3, 3), 60, [895, 1000, 1789, 1000, 1789, 1000, 1000, 1000, 1000], [5242, 5242]),
    ((0, 3, 3, 3, 3), 15, [1000, 1000, 1000, 1000, 1000, 1000], [6005]),
    ((3,3,3,3,3),1,[],[]),
]
GOLDEN = (0,0,1,1,2)
edges = list(combinations(range(5),2))
matchings = []
G = []
for v in range(5):
    a,b,c,d = sorted(set(range(5))-{v})
    matches = [[(a,b),(c,d)], [(a,c),(b,d)], [(a,d),(b,c)]]
    matchings.append(matches)
    G.append([tuple(1 if v in e else -1 if e in m else 0 for e in edges) for m in matches])

def orbit(k):
    members = set()
    for p in permutations(range(5)):
        row = [3]*5
        for v,j in enumerate(k):
            if j == 3:
                continue
            m = sorted(tuple(sorted((p[a],p[b]))) for a,b in matchings[v][j])
            row[p[v]] = next(i for i,M in enumerate(matchings[p[v]]) if sorted(M)==m)
        members.add(tuple(row))
    return members

def positive_definite(A):
    # Schur complements exact rational LDL^T
    A = [list(row) for row in A]
    for k in range(len(A)):
        p=A[k][k]
        if p<=0:return False
        for i in range(k+1,len(A)):
            for j in range(k+1,len(A)):
                A[i][j]-=A[i][k]*A[k][j]/p
    return True

covered = orbit(GOLDEN)
assert len(covered)==12
for k,n,D,Y in CERTIFICATES:
    O=orbit(k)
    assert len(O)==n and not (covered & O)
    covered |= O
    rows=[G[v][j] for v,j in enumerate(k) if j!=3]
    h=len(rows)
    if not h:continue
    used=[i for i in range(10) if any(r[i] for r in rows)]
    C=[[r[i] for i in used] for r in rows]
    d=[F(t,1000) for t in D]; y=[F(t,1000) for t in Y]
    assert len(d)==len(used) and len(y)==h
    N=[[ (y[i] if i==j else F(0))-sum(F(C[i][e]*C[j][e],1)/d[e] for e in range(len(used))) for j in range(h)] for i in range(h)]
    assert positive_definite(N),k
    bound=-h+(sum(d)+sum(y))/4
    assert bound < F(4635,1000), (k,bound)
    if h==3: assert bound <= F(4084,1000)
    if h==4: assert bound <= F(4360,1000)
assert len(covered)==4**5
# GOLDEN orbit: d_e=phi on five edges and sqrt(5) on five edges,
# y_v=(1+3sqrt(5))/2. For ordering vertices (0,1,3,2,4),
# N is circulant with diagonal (15-3sqrt5)/10, nearest-neighbor
# coefficient (5-3sqrt5)/10, and next-nearest coefficient sqrt5/5.
# Its exact eigenvalues are 0 (twice), (5-sqrt5)/2 (thrice), proving PSD.
# Thus the golden increase is -5+5*(1+3sqrt5)/4 =(-15+15sqrt5)/4.
# Execute algebraic verification in Q(sqrt(5)).
def q(a=0,b=0): return (F(a),F(b))
def qadd(x,y): return (x[0]+y[0],x[1]+y[1])
def qneg(x): return (-x[0],-x[1])
def qsub(x,y): return qadd(x,qneg(y))
def qmul(x,y): return (x[0]*y[0]+5*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def qsum(seq):
    total=q()
    for x in seq:total=qadd(total,x)
    return total
phi_inv=q(-F(1,2),F(1,2))
sqrt5_inv=q(0,F(1,5))
inv_d=[phi_inv,sqrt5_inv,sqrt5_inv,phi_inv,sqrt5_inv,phi_inv,sqrt5_inv,phi_inv,phi_inv,sqrt5_inv]
C=[G[v][j] for v,j in enumerate(GOLDEN)]
Y=q(F(1,2),F(3,2))
N=[[qsub(Y if i==j else q(),qsum(qmul(q(C[i][e]*C[j][e]),inv_d[e]) for e in range(10))) for j in range(5)] for i in range(5)]
order=[0,1,3,2,4]
a=q(F(3,2),-F(3,10));b=q(F(1,2),-F(3,10));c=q(0,F(1,5))
entries=[a,b,c,c,b]
assert all(N[order[i]][order[j]]==entries[(j-i)%5] for i in range(5) for j in range(5))
cos72=q(-F(1,4),F(1,4));cos144=q(-F(1,4),-F(1,4))
def lam(c1,c2):return qsum([a,qmul(q(2),qmul(b,c1)),qmul(q(2),qmul(c,c2))])
assert [lam(q(1),q(1)),lam(cos72,cos144),lam(cos144,cos72)] == [q(F(5,2),-F(1,2)),q(),q(F(5,2),-F(1,2))]
assert 5>F(2236,1000)**2 # strict lower bound for gain
print("covered all 1024 binary choice patterns, all 22 other orbits strictly below golden; exact golden dual PSD")

# Consequence for arbitrary (not necessarily binary) POVMs.
# For active vertices, L_i=1/2+eps_i, eps_i>=0 after scaling, with
# L_i+||s_i||=1. Set E=sum eps_i. Normalizing light Bloch vectors by
# 2L_i makes each row a convex mixture of binary projective choices.
# Therefore gain G <= B_h +4E, where B_h is the binary gain max for h
# active vertices (triangle residual: 6E, extra trace cost: 2E).
# The independent row-mean/deviation spectral bound gives
# G <= -h-2E+sqrt(20h-40E+80 sum_i eps_i^2). For E<=1/2 it is
# upper bounded by f_h(E) with the sum replaced by E^2. f_h is convex
# because its radicand is a quadratic and the numerator in
# the second derivative is 4*(80)*(20h)-40^2>0. For E>=1/2 use
# G <= -h-2E+sqrt(20h).
# Verify exact piecewise bounds (binary h=5 B5 <4.636):
for h, b, split, cap in [
    (3,F(4084,1000),F(80,1000),F(4411,1000)),
    (4,F(4360,1000),F(75,1000),F(4660,1000)),
    (5,F(4636,1000),F(47,1000),F(4824,1000)),
]:
    assert b+4*split<=cap
    for E in [split,F(1,2)]:
        A=20*h-40*E+80*E*E
        B=cap+h+2*E
        assert B>0 and B*B>=A
    # E>=1/2
    assert (cap+h+1)**2>=20*h
# h<=2: -h+sqrt(20h) <= 4.325.
assert (F(4325,1000)+2)**2>=40
assert (F(4325,1000)+1)**2>=20
assert 5<F(22361,10000)**2  # sqrt5<2.2361 -> B5 <4.636
assert F(70+3*F(4824,1000),160)==F(52795,100000)
print("Intermediate binary-rounding bound 0.52795 verified. See certify_decagon_optimum.py for equality.")

# Verify spectral identities behind the arbitrary upper bound, all exact.
# For D of size 15x10, write D_(v,j) = A_v + Delta_(v,j), where A_v
# is the average over the 3 matchings. Then A A^T=(16I-2J)/3,
# A Delta^T=0, and Delta^T Delta is 4 times a projection.
def dot(a,b):return sum(x*y for x,y in zip(a,b))
A=[[sum(F(G[v][j][e],3) for j in range(3)) for e in range(10)] for v in range(5)]
Delta=[[F(G[v][j][e])-A[v][e] for e in range(10)] for v in range(5) for j in range(3)]
assert all(dot(A[v],A[w])==F(16*(v==w)-2,3) for v in range(5) for w in range(5))
assert all(dot(x,y)==0 for x in A for y in Delta)
assert all(sum(Delta[3*v+j][e] for j in range(3))==0 for v in range(5) for e in range(10))
P=[[sum(r[e]*r[f] for r in Delta)/4 for f in range(10)] for e in range(10)]
assert all(dot(P[e],P[f])==P[e][f] for e in range(10) for f in range(10))
print("verified exact row-mean/deviation spectral identities")

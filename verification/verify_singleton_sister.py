#!/usr/bin/env python3
"""Exact finite checks for the five-qubit erasure/syndrome/metadata experiment.

Uses only the Python standard library. Pauli phases are ignored since they
do not affect syndrome or logical class. Q(sqrt(5)) arithmetic is rational.
The early optimization checks classical bits; the equivalence of a single
qubit POVM with a convex mixture of classical-bit channels is the
Frenkel-Weiner theorem, not a numerical assumption here.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations, product
from math import sqrt

@dataclass(frozen=True)
class Q:
    a: F = F(0)
    b: F = F(0)
    def __add__(self, x):
        x = q(x)
        return Q(self.a+x.a, self.b+x.b)
    __radd__ = __add__
    def __neg__(self):
        return Q(-self.a, -self.b)
    def __sub__(self, x):
        return self + (-q(x))
    def __rsub__(self, x):
        return q(x) + (-self)
    def __mul__(self, x):
        x = q(x)
        return Q(self.a*x.a+5*self.b*x.b, self.a*x.b+self.b*x.a)
    __rmul__ = __mul__
    def __truediv__(self, x):
        x = q(x)
        z = x.a*x.a-5*x.b*x.b
        return self*Q(x.a/z,-x.b/z)
    def __rtruediv__(self, x):
        return q(x)/self
    def value(self):
        return float(self.a)+sqrt(5)*float(self.b)
    def sign(self):
        # Exact sign of a+b sqrt(5), including opposite-sign coefficients.
        a,b = self.a,self.b
        if not a: return (b>0)-(b<0)
        if not b: return (a>0)-(a<0)
        if (a>0)==(b>0): return 1 if a>0 else -1
        if a*a>5*b*b: return 1 if a>0 else -1
        if a*a<5*b*b: return 1 if b>0 else -1
        return 0

def q(x):
    return x if isinstance(x,Q) else Q(F(x))

SQ5 = Q(F(0),F(1))
STABILIZERS = ("XZZXI","IXZZX","XIXZZ","ZXIXZ")
PAIRS = list(combinations(range(5),2))
PAULI = {"I":(0,0),"X":(1,0),"Y":(1,1),"Z":(0,1)}

def symplectic(p,r):
    return sum(PAULI[a][0]*PAULI[b][1]+PAULI[a][1]*PAULI[b][0]
               for a,b in zip(p,r))%2

def syndrome(p):
    return tuple(symplectic(p,g) for g in STABILIZERS)

def logical(p):
    # Syndrome-relative recovery may permute these four labels; the
    # partition into four common logical classes is unchanged.
    return symplectic(p,"XXXXX"), symplectic(p,"ZZZZZ")

def enumerate_cases():
    groups = {}
    count = 0
    for k,(i,j) in enumerate(PAIRS):
        seen=set()
        for a,b in product(PAULI,repeat=2):
            p=["I"]*5
            p[i],p[j]=a,b
            s=syndrome(p)
            assert s not in seen
            seen.add(s)
            groups.setdefault(s,{}).setdefault(logical(p),[]).append(k)
            count += 1
        assert len(seen)==16
    assert count==160 and len(groups)==16
    assert list(groups[(0,0,0,0)].values())==[list(range(10))]
    return count,groups

def vertex_partitions(groups):
    """Recover K5 vertex partition, 3 syndromes per vertex."""
    parts = []
    for v in range(5):
        star = tuple(k for k,p in enumerate(PAIRS) if v in p)
        matches = []
        for s,g in groups.items():
            values = tuple(sorted(map(tuple,g.values())))
            if star in values: matches.append((s,values))
        assert len(matches)==3
        partition = matches[0][1]
        assert all(p==partition for _,p in matches)
        assert sorted(map(len,partition))==[2,2,2,4]
        assert sorted(k for g in partition for k in g)==list(range(10))
        for g in partition:
            if g!=star:
                assert len(set(sum((PAIRS[i] for i in g),())))==4
                assert v not in set(sum((PAIRS[i] for i in g),()))
        parts.append(partition)
    return tuple(parts)

def early_max(parts):
    best = -1
    witness = None
    for bits in product((0,1),repeat=10):
        score = sum(sum(max(sum(bits[i]==b for i in g) for g in part)
                        for b in (0,1)) for part in parts)
        if score > best: best,witness=score,bits
    assert best==24
    return F(10+3*best,160),witness

# Inner products of the ten equatorial pure flag Bloch vectors are
# exact elements of Q(sqrt(5)); g_i denotes angle pi*k_i/5.
ANGLE_STEPS=(0,3,1,4,6,9,7,2,5,8)
C0=Q(F(1)); C1=(1+SQ5)/4; C2=(SQ5-1)/4
COS=(C0,C1,C2,-C2,-C1,-C0,-C1,-C2,C2,C1)
GRAM=tuple(tuple(COS[(i-j)%10] for j in ANGLE_STEPS) for i in ANGLE_STEPS)

def vec(g):
    return tuple(q(int(i in g)) for i in range(10))
def add(a,b):
    return tuple(x+y for x,y in zip(a,b))
def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))
def scale(a,c):
    return tuple(x*c for x in a)
def sqnorm(a):
    return sum(a[i]*a[j]*GRAM[i][j]
               for i in range(10) for j in range(10))

def decagon_cert(parts):
    T=(13+3*SQ5)/4
    D=(1+3*SQ5)/2
    reports=[]
    for partition in parts:
        star=next(g for g in partition if len(g)==4)
        A=vec(star)
        # For a binary decision between any pair, score is
        # (n1+n2+max(|n1-n2|,|R1-R2|))/2. Bound every pair exactly.
        active=[]
        for g,h in combinations(partition,2):
            cap=2*T-len(g)-len(h)
            assert (cap-q(abs(len(g)-len(h)))).sign()>=0
            remainder = cap*cap-sqnorm(sub(vec(g),vec(h)))
            assert remainder.sign()>=0
            if remainder.sign()==0:
                active.append((g,h))
        assert len(active)==1
        g,h=active[0]
        assert star in (g,h)
        match=h if g==star else g
        B=vec(match)
        assert sqnorm(sub(A,B))==D*D and (D-2).sign()>0
        # Binary HELSTROM dual for group operators W_g=(|g| I + R_g sigma)/2:
        # Y=(T I + C sigma)/2, C=(R_A+R_B+2(R_A-R_B)/D)/2.
        C=scale(add(add(A,B),scale(sub(A,B),2/D)),q(F(1,2)))
        # The dual is feasible for all groups, not only the two active
        # hypotheses. This proves unrestricted fixed-state optimality.
        inactive_slacks=[]
        for grp in partition:
            margin = T-len(grp)
            assert margin.sign()>0
            n2 = sqnorm(sub(C,vec(grp)))
            assert (margin*margin-n2).sign()>=0
            if grp in (star,match):
                assert margin*margin==n2
            else:
                # Strict positive slack rules out any positive effect for
                # these two inactive hypotheses in an optimal grouped POVM.
                candidates = (q(F(1,2)),(1+SQ5)/4)
                s=next(s for s in candidates if (margin-2*s).sign()>=0
                       and (margin-2*s)*(margin-2*s)==n2)
                assert s.sign()>0
                inactive_slacks.append(s)
        assert set(inactive_slacks)=={q(F(1,2)),(1+SQ5)/4}
        reports.append((star,match))
    fidelity=(10+3*5*T)/160
    assert fidelity==(47+9*SQ5)/128
    return fidelity,reports

def main():
    count,groups=enumerate_cases()
    parts=vertex_partitions(groups)
    early,encoding=early_max(parts)
    late,active=decagon_cert(parts)
    print("Pauli cases:",count,"; syndromes:",len(groups))
    print("Lexicographic pairs:",tuple(tuple(i+1 for i in p) for p in PAIRS))
    print("Early optimum:",early,"=",float(early),"witness bits:",encoding)
    print("Decagon binary and unrestricted fixed-state optimum:",
          "(47+9 sqrt(5))/128 =",late.value())
    for v,(star,match) in enumerate(active,1):
        print("Vertex",v,": active groups (edge indices from 0):",star,match)
    print("Optimal grouped POVM: 1 nonzero effect at trivial syndrome,",
          "2 nonzero effects at each of 15 nonzero syndromes")

if __name__=="__main__":
    main()

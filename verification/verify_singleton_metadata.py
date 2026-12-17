#!/usr/bin/env python3
"""Exact finite-field structural checks for the QMDS metadata converse.

No external dependencies. Verify the CSS RS construction, error/syndrome
bijections, full-support Choi orthogonality and Gram-overlap bounds; compute
one-flag and selected classical flag decoding fidelities by exact counts.
These are finite checks of the construction, not the proof for arbitrary codes.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import comb


def dot(a, b, q):
    return sum(x*y for x,y in zip(a,b)) % q


def rref(rows, q):
    a = [list(r) for r in rows]
    pivots=[]
    for j in range(len(a[0])):
        i=next((i for i in range(len(pivots),len(a)) if a[i][j]),None)
        if i is None: continue
        s=len(pivots); a[i],a[s]=a[s],a[i]
        z=pow(a[s][j],-1,q); a[s]=[(z*x)%q for x in a[s]]
        for h in range(len(a)):
            if h==s: continue
            c=a[h][j]; a[h]=[(x-c*y)%q for x,y in zip(a[h],a[s])]
        pivots.append(j)
        if len(pivots)==len(a): break
    return a[:len(pivots)], pivots


def modspan(v, reduced, pivots, q):
    v=list(v)
    for r,p in zip(reduced,pivots):
        c=v[p]; v=[(x-c*y)%q for x,y in zip(v,r)]
    return tuple(v)


def rs_css(n,t,q):
    a=list(range(n)); w=[]
    for x in a:
        z=1
        for y in a:
            if x!=y: z=z*(x-y)%q
        w.append(pow(z,-1,q))
    A=[[pow(x,j,q) for x in a] for j in range(t)]
    B=[[v*pow(x,j,q)%q for x,v in zip(a,w)] for j in range(t)]
    assert all(dot(x,z,q)==0 for x in A for z in B)
    AR,AP=rref(A,q); BR,BP=rref(B,q)
    assert len(AP)==len(BP)==t
    return A,B,AR,AP,BR,BP


def run(n,t,q):
    A,B,AR,AP,BR,BP=rs_css(n,t,q)
    Elist=list(combinations(range(n),t)); N=len(Elist); k=n-2*t
    full_keys=[]; all_keys=[]; tables=[]
    nz=(q*q-1)**t
    assert 2*t<n<=q
    for E in Elist:
        syndromes=set(); full=set(); whole=set(); counts=Counter()
        for labels in product(range(q*q), repeat=t):
            x=[0]*n; z=[0]*n
            for i,l in zip(E,labels): x[i],z[i]=divmod(l,q)
            s=tuple(dot(x,b,q) for b in B)+tuple(dot(z,a,q) for a in A)
            c=modspan(x,AR,AP,q)+modspan(z,BR,BP,q)
            assert s not in syndromes and c not in whole
            syndromes.add(s); whole.add(c)
            if all(labels): full.add(c)
            counts[s,c]+=1
        assert len(syndromes)==len(whole)==q**(2*t) and len(full)==nz
        full_keys.append(full); all_keys.append(whole); tables.append(counts)
    off=0; max_full=0
    for i,j in combinations(range(N),2):
        E,F=Elist[i],Elist[j]; h=len(set(E)&set(F)); u=2*t-h
        actual=len(all_keys[i]&all_keys[j]); expected=q**(2*(h+max(0,u-(n-t))))
        # Exact full errors in different sets have no common raw Pauli.
        # Nonidentical Choi vectors are orthogonal unless they differ by a stabilizer.
        assert actual==expected,(E,F,actual,expected)
        m=len(full_keys[i]&full_keys[j]); max_full=max(max_full,m); off+=2*m
        assert m <= (0 if u<=n-t else q**(2*(3*t-n)))
    if n>=3*t: assert off==0
    else: assert off<=N*(N-1)*q**(2*(3*t-n))
    def value(groups):
        score=0
        for group in groups:
            tab=Counter()
            for i in group: tab.update(tables[i])
            best=defaultdict(int)
            for (s,c),v in tab.items(): best[s]=max(best[s],v)
            score+=sum(best.values())
        return Fraction(score,N*q**(2*t))
    print(f'n={n} t={t} q={q} k={k} N={N} full_errors/event={nz}; full_Gram_offdiag_sq={off} max_pair={max_full}')
    partial=1-Fraction(nz,q**(2*t))
    for d in sorted(set([1,2,min(3,N),N])):
        groups=[[i] for i in range(d-1)]+[list(range(d-1,N))]
        f=value(groups)
        bound=Fraction(d,N)+partial
        # Gram theorem's square-root correction is verified by exact rational squaring.
        if n>=3*t: assert f<=bound
        elif f>bound: assert (f-bound)**2<=Fraction(d*(N-1),N*q**(2*k))
        assert f>=Fraction(d,N)
        if t==1: assert f==Fraction(d,N)*(1-Fraction(1,q*q))+Fraction(1,q*q)
        print(f'  d={d}: chosen_partition_F={f} ({float(f):.8f})')
    assert value([[i] for i in range(N)])==1

if __name__=='__main__':
    for args in [(4,1,5),(6,2,7),(5,2,5)]: run(*args)
    print('All exact finite-field checks passed.')

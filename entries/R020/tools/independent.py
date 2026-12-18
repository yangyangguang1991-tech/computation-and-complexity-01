"""Tests both binary-rank identities for all ordered pairs of nonempty graphs with at most three vertices."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

def graphs(n):
    edges = list(combinations(range(n), 2))
    for mask in range(1 << len(edges)):
        yield [e for j, e in enumerate(edges) if mask >> j & 1]

def rank(vectors):
    pivots = {}
    for x in vectors:
        while x:
            j = x.bit_length()
            if j not in pivots:
                pivots[j] = x
                break
            x ^= pivots[j]
    return len(pivots)

def info(n,E):
    A=[sum(1<<j for j in range(n) if (min(i,j),max(i,j)) in E) for i in range(n)]
    r=rank(A)
    assert r%2==0
    return r,rank(A+[(1<<n)-1])-r
for n,m in product(range(1,4),repeat=2):
    for G in graphs(n):
        for H in graphs(m):
            K=[(i,j) for i,j in combinations(range(n*m),2)
               if (i//m,j//m) in G or (i//m==j//m and (i%m,j%m) in H)]
            r,t=info(n,G)
            u,v=info(m,H)
            assert info(n*m,K)==(n*u+v*r,t*v)
print("R020 independent calculation passed.")

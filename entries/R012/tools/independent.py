"""Counts distinct labeled graphs with a fixed bipartition through six vertices and verifies the exponent normalization."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for n in range(2,7):
    a=n//2
    cross=[(u,v) for u in range(a) for v in range(a,n)]
    codes={sum((1<<(u*n+v)) for (u,v),b in zip(cross,w) if b)
           for w in product([0,1],repeat=len(cross))}
    assert len(codes)==2**(n*n//4)
    assert F(len(cross),comb(n,2))==F(n*n//4,comb(n,2)) >= F(1,2)
print("R012 independent calculation passed.")

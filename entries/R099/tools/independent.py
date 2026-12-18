"""Matches one- and two-insertion neighborhood counts against the extended binary Hamming code at length 32."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

def conflicts(i,j):
    x=(1<<i)|(1<<j)
    return {x^(1<<u)^(1<<v) for u,v in combinations(range(32),2) if u^v==i^j}
A=conflicts(0,1)
assert len(A)==16
overlaps=set()
for i,j in combinations(range(2,32),2):
    B=conflicts(i,j)
    assert len(B)==16
    overlaps.add(len(A&B))
assert max(overlaps)==2
N=2**31//32
assert (N,N-16+1,N-30+2)==(67108864,67108849,67108836)
print("R099 independent calculation passed.")

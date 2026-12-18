"""Checks the purity sandwich and equality cases on all ordered spectra with denominator at most twelve."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

def compositions(n, m):
    if m == 1:
        yield (n,)
        return
    for j in range(n + 1):
        for w in compositions(n - j, m - 1):
            yield (j,) + w

for d in range(1,6):
    for N in range(1,13):
        for w in compositions(N,d):
            r=sum(x>0 for x in w)
            p=F(sum(x*x for x in w),N*N)
            B=F(max(w)*r,N)
            assert B>=1 and F(1,r)<=p<=B/r
            assert (p==F(1,r))==(len(set(w)-{0})==1)
print("R060 independent calculation passed.")

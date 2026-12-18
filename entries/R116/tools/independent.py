"""Enumerates block decompositions and bounds products by the largest per-site contribution without taking floating roots."""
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

from functools import lru_cache
@lru_cache(None)
def ways(k,b):
    if k==0:
        return [()]
    return [(j,)+tail for j in range(1,min(k,b)+1) for tail in ways(k-j,b)]
for b in range(1,5):
    vals=[1,3,10,26,99][:b+1]
    top=max(range(1,b+1),key=lambda j:vals[j]**(12//j))
    for k in range(1,13):
        for p in ways(k,b):
            assert prod(vals[j] for j in p)**top<=vals[top]**k
print("R116 independent calculation passed.")

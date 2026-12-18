"""Verifies the grouping inequality over all positive ordered group sizes through total size fourteen."""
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

for n in range(1,15):
    for g in range(1,n+1):
        for parts in compositions(n-g,g):
            assert prod((m+2) for m in parts)*g**g <= (g+n)**g
print("R120 independent calculation passed.")

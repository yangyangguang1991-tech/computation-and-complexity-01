"""Verifies the stack-sum stopping rule by dynamic programming for every pair of short binary stacks."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

from functools import lru_cache
stacks=[p for p in product(range(2),repeat=4) if len(set(p))==2]
for a,b in product(stacks,repeat=2):
    @lru_cache(None)
    def shortest(i,j):
        if len(set(a[:i]))==len(set(b[:j]))==2:
            return 0
        return 1+min(shortest(i+1,j) if i<4 else 99,shortest(i,j+1) if j<4 else 99)
    first=lambda p:1+max(p.index(0),p.index(1))
    assert shortest(0,0)==first(a)+first(b)
print("R037 independent calculation passed.")

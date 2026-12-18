"""Enumerates complete sample paths for disjoint binary supports and compares the exact joint completion probability."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for r,m in [(1,3),(2,2)]:
    q=2**r
    states=list(product(range(q),repeat=m))
    for t in range(1,5):
        count=sum(all(any(row[i]==0 for row in path) for i in range(m))
                  for path in product(states,repeat=t))
        assert F(count,len(states)**t)==(1-F(q-1,q)**t)**m
print("R032 independent calculation passed.")

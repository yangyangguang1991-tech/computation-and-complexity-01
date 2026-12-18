"""Checks sorted pairing for the scalar overlap objective, including unequal register dimensions and zero padding."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for m in range(1,6):
    for x in combinations_with_replacement(range(4),m):
        a=tuple(sorted(x+(0,)*(5-m)))
        b=(0,1,1,2,3)
        assert sum(u*v for u,v in zip(a,b))==max(sum(u*v for u,v in zip(z,b)) for z in permutations(a))
        assert sum(u*u for u in a)==sum(u*u for u in x)
print("R073 independent calculation passed.")

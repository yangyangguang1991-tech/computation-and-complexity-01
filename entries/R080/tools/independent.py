"""Checks the count of distinct complex grid points and its invariance under repeated calls."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for d,h in product(range(1,4),range(1,5)):
    points={tuple(complex(*x) for x in w) for w in product(product(range(h),repeat=2),repeat=d)}
    assert len(points)==h**(2*d)
    assert len({p for p in points for _ in range(5)})==len(points)
print("R080 independent calculation passed.")

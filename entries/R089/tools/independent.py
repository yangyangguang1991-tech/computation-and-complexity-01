"""Checks exact geometric amplification and its two-sided truncated linear bound on rational residuals."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for r in [F(1,2),F(2,3),F(4,5)]:
    for k,m in product(range(1,33),range(1,26)):
        p=r**m
        x=k*p
        y=1-(1-p)**k
        assert x/(1+x)<=y<=min(1,x)
        assert min(1,x)/2<=y
print("R089 independent calculation passed.")

"""Bounds the coherent-probe witness using squared rational comparisons at 160 combinations of brightness and error."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

# Use integer brightness multiples of the error-log scale and the analytic factorial bound.
for h in range(1,21):
    for L in [F(1,10**j) for j in [1,3,9,30]]+[F(1),F(h),F(2*h),F(100*h)]:
        m=ceil(48*max(1,h/log(exp(1)+h/float(L))))
        # 3 exceeds e, hence the test below is stronger than comparison with exp(-2h).
        if 16*3**(2*h)>2**m:
            assert 16*(3*L)**m*3**(2*h)<=m**m
        assert F(16,2**m)<=F(1,3**(2*h)) or F(16*L**m,factorial(m))<=F(1,3**(2*h))
print("R077 independent calculation passed.")

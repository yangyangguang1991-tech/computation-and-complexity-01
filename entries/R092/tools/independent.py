"""Checks an exact power subsequence in the regime of growing first-order and vanishing second-order error."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for j in range(1,101):
    q=F(1,2)
    m=3*j
    k=2**(4*j)
    assert k*q**m==2**j
    assert k*q**(2*m)==F(1,2**(2*j))
print("R092 independent calculation passed.")

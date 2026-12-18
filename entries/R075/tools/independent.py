"""Enumerates the integer-seed feasibility window and checks its relation to the real-valued threshold."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for D,k in product(range(1,31),range(1,61)):
    m=isqrt(k-1)+1
    h=D**3//k**4
    assert (m<=h)==(m*m>=k and k**4*m<=D**3)
    assert (k**9<=D**6)==(k**3<=D**2)
    if m<=h:
        assert k**3<=D**2
    if m*m==k:
        assert (m<=h)==(k**3<=D**2)
print("R075 independent calculation passed.")

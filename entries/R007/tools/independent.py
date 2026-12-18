"""Checks the gain comparison and the boundary at survival probability 2/5 by rational arithmetic."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for j in range(40,101):
    q = F(j,100)
    u = 1-q
    diff = q*(1+u*u/(4*q-1))-(1-q/2)**2
    assert diff == (5*q-2)**2/(4*(4*q-1))
    assert (diff>0)==(j>40)
print("R007 independent calculation passed.")

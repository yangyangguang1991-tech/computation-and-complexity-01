"""Tests the assisted capacity at rank one, at saturation and across intermediate integer budgets."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for D,k,q in product(range(1,17),repeat=3):
    v=[min(D*D,k*q*q,D*q*e) for e in range(1,D+1)]
    assert v==sorted(v)
    assert v[0]==min(k*min(q,D)**2,D*min(q,D))
    assert v[-1]==min(D*D,k*q*q)
    if q>=D:
        assert v==[D*D]*D
print("R071 independent calculation passed.")

"""Checks the saturated, unsaturated and one-seed branches by exact squared comparisons for small resource budgets."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for D,k,q in product(range(1,18),repeat=3):
    if k*q==1:
        continue
    Q=min(D,q)
    K=min(k*Q*Q,D*Q)
    assert K==Q*min(D,k*Q)
    assert K<=D**2
    if q>=D:
        assert K==D**2
    if q==1:
        assert K==min(D,k)
    if k*q<=D:
        assert K==k*q*q
    assert F(D**2,K**2)>=F(1,K)
print("R069 independent calculation passed.")

"""Checks the redundancy of the joint threshold with a full message and compares the non-saturated alternatives."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for D,t in product(range(1,13),range(1,7)):
    lower=D*t*t
    for a,b in product((lower,lower+1,2*lower),repeat=2):
        assert a*b>=F(D**4*t**4,D**2)
    assert lower**2==D**2*t**4
    if D>1:
        assert lower**2<D**4*t**4
print("R074 independent calculation passed.")

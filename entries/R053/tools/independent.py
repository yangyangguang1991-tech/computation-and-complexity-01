"""Proves the signs of the displayed scalar constants by rational exponential bounds, independently of the asymptotic remainder."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

# Taylor bounds for e with a geometric majorant on the tail.
lo=sum(F(1,factorial(i)) for i in range(13))
hi=lo+F(14,13*factorial(13))
for q in [2,3]:
    lower=F(1,q-1)-F(1,2*(q*q-1))-1/lo-lo**(-q)/(1-lo**(-q*(q-1)))
    assert lower>0
assert F(1,3)-1/hi<0
print("R053 independent calculation passed.")

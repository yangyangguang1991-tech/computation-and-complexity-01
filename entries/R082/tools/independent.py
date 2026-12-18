"""Verifies the Poisson photon-tail ratio bound used in a fixed-brightness truncation."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for L in range(1,6):
    for n in range(L+1,26):
        a=F(L**n,factorial(n))
        upper=a/(1-F(L,n+1))
        partial=sum(F(L**i,factorial(i)) for i in range(n,n+31))
        assert a<partial<upper
print("R082 independent calculation passed.")

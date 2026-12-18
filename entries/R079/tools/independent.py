"""Checks the unequal coordinate bottleneck despite identical scalar capacities, and exhausts the small homogeneous cases."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for D in range(4,33):
    def pair(q,k):
        return min(q,D),min(q*k,D)
    a,b=pair(1,4),pair(2,1)
    def W(x,y):
        return prod(map(min,x,y))
    assert prod(a)==prod(b)==4 and W(a,b)==2
    for q,k in product(range(1,9),repeat=2):
        assert W(pair(q,k),pair(q,k))==min(q,D)*min(k*q,D)
print("R079 independent calculation passed.")

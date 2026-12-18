"""Counts nonzero binary targets, hyperplane complements and boundary exponents in the illustrated parameter cases."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for m in range(1,11):
    B=2**m
    for v in range(1,B):
        assert sum((v&x).bit_count()%2 for x in range(1,B))==B//2
    assert len(set(range(B))-{0})==B-1
k=2
assert 3*k<=6<4*k
assert F(1,8//(2*k))==F(1,2)
print("R108 independent calculation passed.")

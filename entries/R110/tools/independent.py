"""Checks the dimension gap, listed syndrome ranges and scaling comparison for the length-32 example."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

base=2**(32-17)
extra=2**12
holes=(48164,109470,120914)
assert len(set(holes))==3 and all(0<x<2**17 for x in holes)
threshold=F(13*base,90)
assert extra==base//8 and extra<ceil(threshold)==4734
assert 4733<threshold<4734
for h,c in product(range(2,20),range(1,20)):
    assert F(base,c)/F(base,h*c)==h
print("R110 independent calculation passed.")

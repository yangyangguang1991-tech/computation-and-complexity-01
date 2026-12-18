"""Counts covered tables at small request sizes and bounds the discrepancy from the Poisson expression."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for j in (1,2):
    for k in range(1,6):
        q=3**j
        covered=sum(0 in r for r in product(range(q),repeat=k))
        assert F(covered,q**k)==1-F(q-1,q)**k
for j in range(1,20):
    u=F(1,3**j)
    # Summing the log series bounds the scaled exponent error.
    assert u/2 <= u/(2*(1-u)) <= u
print("R048 independent calculation passed.")

"""Checks the Bell output trace norm, the product benchmark and the visibility crossover on a rational mesh."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for j in range(301):
    p = F(j,300)
    spectrum = [3*p/4] + [-p/4]*3
    assert sum(spectrum)==0
    bell = sum(map(abs,spectrum))
    assert (bell>1)==(p>F(2,3))
    assert max(bell,1)==max(1,3*p/2)
print("R003 independent calculation passed.")

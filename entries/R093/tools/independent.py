"""Recovers degree-bounded polynomials from weight samples using exact Lagrange interpolation through degree sixteen."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for T in range(1,9):
    xs=range(2*T+1)
    for d in xs:
        for z in [2*T+1,2*T+3]:
            assert sum(x**d*prod(F(z-y,x-y) for y in xs if y!=x) for x in xs)==z**d
print("R093 independent calculation passed.")

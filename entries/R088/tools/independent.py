"""Computes all four joint deadline outcomes by direct enumeration of equiprobable elementary events."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

C=Counter((a==0,b<5) for a,b in product(range(4),range(8)))
assert sum(C.values())==32
assert C[True,True]==5 and C[False,False]==9
assert sum(c for z,c in C.items() if any(z))==23
print("R088 independent calculation passed.")

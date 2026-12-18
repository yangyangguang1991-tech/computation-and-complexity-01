"""Evaluates the stated fourth-power margin and both root comparisons using integer-scaled decimal endpoints."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

u=F("9.39936538583806981504")
v=F("88.34806965700898336280")
assert v-u*u>F("0.000000000518136")
assert u<F("3.065838447446")**2
assert v>F("3.065838447450")**4
print("R117 independent calculation passed.")

"""Isolates the positive recurrence root with a rational interval of width below 10^(-20)."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

def f(x):
    return x**6-3*x-18
a,b=F(1),F(2)
for _ in range(70):
    m=(a+b)/2
    if f(m)<0:
        a=m
    else:
        b=m
assert f(a)<0<=f(b) and b-a<F(1,10**20)
assert F("1.687125")<a<b<F("1.687127")
print("R068 independent calculation passed.")

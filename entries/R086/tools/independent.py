"""Checks finite stopping indices against geometric lower and upper envelopes with rational gaps."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for a,b in [(2,3),(3,5),(5,5)]:
    for eps in (F(1,10),F(1,1000),F(1,10**9)):
        first=lambda c:min(m for m in range(50) if F(1,c**m)<=eps)
        target=min(m for m in range(50) if (F(1,a**m)+F(1,b**m))/2<=eps)
        assert first(b)<=target<=first(a)
print("R086 independent calculation passed.")

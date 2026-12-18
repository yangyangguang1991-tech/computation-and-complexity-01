"""Checks the layer decomposition of the heterogeneous cross capacity and the strict loss for crossed coordinates."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

coords=[(u,v) for u in range(1,8) for v in range(u,8)]
for (a,b),(c,d) in product(coords,repeat=2):
    w=min(a,c)*min(b,d)
    assert w==sum(i<=a and j<=b and i<=c and j<=d for i,j in product(range(1,8),repeat=2))
    assert (w<min(a*b,c*d))==((a-c)*(b-d)<0)
print("R081 independent calculation passed.")

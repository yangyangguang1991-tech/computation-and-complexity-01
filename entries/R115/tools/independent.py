"""Checks the one-site algebraic base by exact arithmetic in the quadratic field and brackets it with rational endpoints."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

# A pair (x,y) represents x+y sqrt(13).
def mul(a,b):
    x,y=a
    u,v=b
    return x*u+13*y*v,x*v+y*u
a=F(11,4),-F(1,4)
c=F(22,6),-F(1,6)
assert mul(a,(c[0]-a[0],c[1]-a[1]))==(F(9,4),0)
lo,hi=F("3.065741454089"),F("3.065741454090")
assert (22-6*hi)**2<13<(22-6*lo)**2 and hi<F(22,6)
print("R115 independent calculation passed.")

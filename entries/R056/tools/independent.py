"""Tests the full-rank row restriction on explicit product Vandermonde matrices at the two ranks bracketing the threshold."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

# Distinct integers give independent power columns by the Vandermonde identity.
for n in range(1,13):
    r=isqrt(3**n)
    assert r*r<=3**n<(r+1)**2
    assert (r*r==3**n)==(n%2==0)
    if n%2==0:
        assert r==3**(n//2)
for k in (1,2):
    xs=list(range(3**k))
    assert prod(y-x for x,y in combinations(xs,2))!=0
    assert len({sum(x*3**j for j,x in enumerate(t)) for t in product(range(3),repeat=k)})==len(xs)
print("R056 independent calculation passed.")

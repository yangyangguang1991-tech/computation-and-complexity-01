"""Verifies the Gram matrix and isotropic frame identity of the tetrahedral witness."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

S=[v for v in product([-1,1],repeat=3) if prod(v)==1]
assert len(S)==4
assert all(sum(x*y for x,y in zip(u,v))==-1 for u,v in combinations(S,2))
assert all(sum(v[j] for v in S)==0 for j in range(3))
assert all(sum(v[i]*v[j] for v in S)==4*int(i==j) for i,j in product(range(3),repeat=2))
print("R084 independent calculation passed.")

"""Checks every admissible branch subset and every edge-length vector in the range 1 through 5 on the subdivided complete graph."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

E = list(combinations(range(4),2))
for S in product(range(2),repeat=4):
    offsets=[1+S[i]+S[j] for i,j in E]
    for lengths in product(*(range(x,6,2) for x in offsets)):
        k=sum((x-y)//2 for x,y in zip(lengths,offsets))
        n=4+sum(x-1 for x in lengths)
        assert 2*(1+2*sum(S)+k)==n-2+sum(S)
print("R015 independent calculation passed.")

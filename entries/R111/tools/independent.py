"""Counts the exact short-word volume on binary and four-letter alphabets through seven coordinates."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for q in (2,4):
    for n in range(1,8):
        counts=Counter(n-w.count(0) for w in product(range(q),repeat=n))
        for s in range(1,n+1):
            D=sum(comb(n,j)*(q-1)**j for j in range(1,s+1))
            assert sum(counts[j] for j in range(1,s+1))==D
            for a in range(n+1):
                if 2**(2*a)>=D**3:  # delta = 1/2
                    assert F(2**(n-a)*D,2**n)**2<=F(1,D)
print("R111 independent calculation passed.")

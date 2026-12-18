"""Checks integer gluing of adjacent binary marginals, including zero-mass fibers."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

def compositions(n, m):
    if m == 1:
        yield (n,)
        return
    for j in range(n + 1):
        for w in compositions(n - j, m - 1):
            yield (j,) + w

for n in range(8):
    for A in compositions(n,4):
        for B in compositions(n,4):
            if A[0]+A[2]!=B[0]+B[1]:
                continue
            t=Counter()
            for bit in (0,1):
                left=[i for i in (0,1) for _ in range(A[2*i+bit])]
                right=[j for j in (0,1) for _ in range(B[2*bit+j])]
                assert len(left)==len(right)
                t.update((i,bit,j) for i,j in zip(left,right))
            assert [sum(t[i,b,j] for j in (0,1)) for i,b in product(range(2),repeat=2)]==list(A)
            assert [sum(t[i,b,j] for i in (0,1)) for b,j in product(range(2),repeat=2)]==list(B)
print("R016 independent calculation passed.")

"""Enumerates every full-row-rank binary check matrix with three rows and four columns and tests every row deletion."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

def rank(vectors):
    pivots = {}
    for x in vectors:
        while x:
            j = x.bit_length()
            if j not in pivots:
                pivots[j] = x
                break
            x ^= pivots[j]
    return len(pivots)

def size(H):
    return sum(all((v&h).bit_count()%2==0 for h in H) for v in range(16))
total=0
for H in permutations(range(1,16),3):
    if rank(H)<3:
        continue
    total+=1
    assert size(H)==2
    assert all(size(J)==4 for J in combinations(H,2))
assert total==15*14*12
print("R107 independent calculation passed.")

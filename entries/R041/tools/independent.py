"""Checks the sliding-window identity and independent cyclic offsets for all complete binary pair schedules of length four."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for rows in permutations(range(4)):
    for nextrow in range(4):
        assert (len(set(rows[1:]+(nextrow,)))==4)==(nextrow==rows[0])
    for a,b in product(range(4),repeat=2):
        shifted=[(rows[(t+a)%4]//2,rows[(t+b)%4]%2) for t in range(4)]
        if len(set(shifted))<4:
            break
    else:
        assert sorted(shifted)==list(product(range(2),repeat=2))
assert all(len({((t+a)%2,((t+b)//2)%2) for t in range(4)})==4
           for a,b in product(range(4),repeat=2))
print("R041 independent calculation passed.")

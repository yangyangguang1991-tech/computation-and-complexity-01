"""Checks the indistinguishable final-query completions at every threshold from two to five through 80 bits."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for d in range(2,6):
    for N in range(d,41):
        accept=set(range(d,2*N-d+1,2))
        prefix=(1<<(d-1))-1
        assert prefix.bit_count() not in accept
        for last in range(d-1,2*N):
            assert (prefix | (1<<last)).bit_count() in accept
        assert accept=={2*N-x for x in accept}
print("R095 independent calculation passed.")

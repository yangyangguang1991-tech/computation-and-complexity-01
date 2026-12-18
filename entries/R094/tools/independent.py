"""Checks the centered weight progressions and their reflection symmetry for all admissible offsets through 80 bits."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for N in range(1,41):
    for m in range(min(13,N)):
        W=set(range(N-m,N+m+1,2))
        assert len(W)==m+1
        assert W=={2*N-w for w in W}
        if (N,m)==(20,12):
            assert min(W)==8 and max(W)==32 and len(W)==13
print("R094 independent calculation passed.")

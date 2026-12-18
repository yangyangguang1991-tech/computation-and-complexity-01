"""Compares the pairwise minimum formula with direct summation of nested coordinate layers for all lists of up to four small budgets."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

labels=[(u,v) for u in range(1,4) for v in range(u,4)]
for n in range(1,5):
    for L in product(labels,repeat=n):
        W=sum(min(a,c)*min(b,d) for (a,b),(c,d) in product(L,repeat=2))
        assert W==sum(sum(a>=i and b>=j for a,b in L)**2
                      for i,j in product(range(1,4), repeat=2))
        if len(set(L))==1:
            assert W==n*n*prod(L[0])
print("R072 independent calculation passed.")

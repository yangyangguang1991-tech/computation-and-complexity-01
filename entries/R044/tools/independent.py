"""Computes the capped valuation sum by trial division at every period through 900."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

def count(n):
    s=0
    for p in range(2,n+1):
        k=0
        while n%p==0:
            n//=p
            k+=1
        s+=min(k,2)
        if n==1:
            break
    return s
assert max(map(count,range(1,900)))==5
assert count(900)==6
print("R044 independent calculation passed.")

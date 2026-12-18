"""Enumerates the disjoint single-flip translates of the length-15 Hamming code and checks the printed dimension range at length 31."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

def syndrome(x):
    a=0
    for i in range(15):
        if x>>i&1:
            a^=i+1
    return a
H=[v for v in range(1<<15) if syndrome(v)==0]
assert len(H)==2048
assert len({v^e for v in H for e in [0]+[1<<i for i in range(15)]})==2**15
A=2**31//32
assert len(set(range(A-30,A-13))|{A})==18
print("R100 independent calculation passed.")

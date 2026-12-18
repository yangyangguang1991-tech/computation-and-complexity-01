"""Enumerates undetectable single-flip conflicts for a codimension-one deletion of a length-15 perfect code."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

def syndrome(x):
    s=0
    while x:
        bit=x&-x
        s^=bit.bit_length()
        x-=bit
    return s
C={x for x in range(1,2**15) if syndrome(x)==0}
assert len(C)==2047
E=[0]+[1<<i for i in range(15)]
T={x^e for e in E for x in C}
assert len(T)==2047*16 and T.isdisjoint(E)
assert len(T)+len(E)==2**15
print("R101 independent calculation passed.")

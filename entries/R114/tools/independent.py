"""Verifies the single-site reconstruction map on all four Pauli basis vectors and tensors it through three sites."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

M=[[F(0) for _ in range(4)] for _ in range(4)]
for axis,sign in product(range(1,4),[-1,1]):
    read=[1]+[sign*int(i==axis) for i in range(1,4)]
    report=[1]+[3*sign*int(i==axis) for i in range(1,4)]
    for i,j in product(range(4),repeat=2):
        M[i][j]+=F(report[i]*read[j],6)
assert M==[[int(i==j) for j in range(4)] for i in range(4)]
for n in range(1,4):
    for x,y in product(product(range(4),repeat=n),repeat=2):
        assert prod(M[i][j] for i,j in zip(x,y))==int(x==y)
print("R114 independent calculation passed.")

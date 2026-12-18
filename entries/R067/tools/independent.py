"""Computes product-setting coverage by enumerating Pauli labels and all local settings through four qubits."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

for n in range(1,5):
    settings=list(product([1,2,3],repeat=n))
    sums=[0,0]
    for P in product(range(4),repeat=n):
        if not any(P):
            continue
        hits=sum(all(x==0 or x==y for x,y in zip(P,s)) for s in settings)
        v=F(len(settings),hits)
        sums[0]+=v
        sums[1]+=v*v
    assert sums==[10**n-1,28**n-1]
print("R067 independent calculation passed.")

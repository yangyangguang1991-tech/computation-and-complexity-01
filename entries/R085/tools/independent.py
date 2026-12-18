"""Checks the quaternion trace and norm identities for every signed ternary four-vector."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

vectors=list(product([-1,0,1],repeat=4))
def matrix(v):
    a,b,c,d=v
    return ((a+1j*b,c+1j*d),(-c+1j*d,a-1j*b))
for u in vectors:
    U=matrix(u)
    assert all(sum(U[k][i].conjugate()*U[k][j] for k in range(2))==int(i==j)*sum(x*x for x in u)
               for i,j in product(range(2),repeat=2))
    for v in vectors:
        V=matrix(v)
        assert sum(U[i][j].conjugate()*V[i][j] for i,j in product(range(2),repeat=2))==2*sum(x*y for x,y in zip(u,v))
print("R085 independent calculation passed.")

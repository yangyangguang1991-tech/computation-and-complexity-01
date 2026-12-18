"""Recomputes the terminal linear eigenvalues for parameters three through seven from a factorial quotient."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

def eigen(N):
    rho=F(2*N-1,N*N)
    assert 1-rho==F((N-1)**2,N*N)
    R=F((N-1)**2*2**(N-2)*factorial(N-2),N**2*prod(range(1,2*N-2,2)))
    return ((2*N-1)*R*R-1+rho*rho)/(2*(N-1))
assert list(map(eigen,range(3,8)))==[F(-46,729),F(-381,12800),F(-9572,765625),F(-31595,10287648),F(99490,42706587)]
print("R096 independent calculation passed.")

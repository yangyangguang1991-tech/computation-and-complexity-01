"""Checks the prime-support criterion on every partition of the six prime factors of 30030."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

primes=[2,3,5,7,11,13]
def parts(xs):
    if not xs:
        yield []
        return
    for p in parts(xs[1:]):
        yield [xs[0]]+p
        for j in range(len(p)):
            yield p[:j]+[xs[0]*p[j]]+p[j+1:]
def test(p):
    N=prod(p)
    omega=lambda x:sum(x%a==0 for a in primes)
    return any(min(omega(x),omega(N//x))>=3 for x in p)
P=list(parts(primes))
assert len(P)==203 and prod(primes)==30030
assert all(test(p)==any(sum(x%a==0 for a in primes)==3 for x in p) for p in P)
assert not test((6,35,143)) and test((30,7,11,13))
print("R045 independent calculation passed.")

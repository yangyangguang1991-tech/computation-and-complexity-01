"""Enumerates every matching of up to eight labeled sites and verifies the monotone product envelope using rational test bases."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

def matchings(t):
    if not t:
        yield ()
        return
    yield from matchings(t[1:])
    for j in range(1,len(t)):
        for rest in matchings(t[1:j]+t[j+1:]):
            yield ((t[0],t[j]),)+rest
a,b=F(30657,10000),F(30658,10000)
for n in range(1,9):
    counts=Counter(map(len,matchings(tuple(range(n)))))
    for r in range(n//2+1):
        assert counts[r]==factorial(n)//(factorial(n-2*r)*2**r*factorial(r))
        assert max(a**(n-2*h)*b**(2*h) for h in counts if h<=r)==a**(n-2*r)*b**(2*r)
print("R118 independent calculation passed.")

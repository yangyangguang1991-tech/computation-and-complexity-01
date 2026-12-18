"""Checks exact stopping-time tails for binary matrices by enumerating the span process and verifies the geometric excess constant."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

def rank(vectors):
    pivots = {}
    for x in vectors:
        while x:
            j = x.bit_length()
            if j not in pivots:
                pivots[j] = x
                break
            x ^= pivots[j]
    return len(pivots)

for m in range(1,5):
    states=Counter({frozenset([0]):1})
    tails=F(0)
    for w in range(1,m+10):
        new=Counter()
        for U,c in states.items():
            for x in range(2**m):
                new[U|frozenset(x^y for y in U)]+=c
        states=new
        if w<m:
            continue
        fail=1-F(states[frozenset(range(2**m))],2**(m*w))
        assert 1-fail==prod(1-F(2**j,2**w) for j in range(m))
        assert fail<=F(1,2**(w-m))
        tails+=fail
    excess=sum(F(1,2**i-1) for i in range(1,m+1))
    assert tails<=excess<=tails+F(1,512)
print("R051 independent calculation passed.")

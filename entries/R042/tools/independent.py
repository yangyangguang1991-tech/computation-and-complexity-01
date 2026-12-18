"""Enumerates ternary order-two de Bruijn necklaces and checks the equally spaced permutation condition for every necklace."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

def necklaces(q):
    start=(0,0)
    def extend(w,used):
        if len(w)==q*q:
            if (w[-1],0) not in used:
                yield w
            return
        for a in range(q):
            p=(w[-1],a)
            if p not in used:
                yield from extend(w+(a,),used|{p})
    yield from extend(start,{start})
for q in [2,3,4]:
    found=total=0
    for w in necklaces(q):
        total+=1
        found+=all(len(set(w[j::q]))==q for j in range(q))
    assert total==factorial(q)**q//q**2
    assert (found==0)==(q in [3,4])
print("R042 independent calculation passed.")

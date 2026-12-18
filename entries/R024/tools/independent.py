"""Checks the shadow records against the positive-path criterion for every prefix through 16 rows."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

def shadow(sets):
    return {s ^ (1 << j) for s in sets for j in range(s.bit_length()) if s >> j & 1}

for r in range(1,8):
    family=[s for s in range(1<<(2*r+1)) if s.bit_count()==r]
    covered=set()
    best=0
    gains=[]
    for j,s in enumerate(family,1):
        covered.update(shadow([s]))
        height=2
        survives=True
        for b in reversed(range(2*r+1)):
            height+=1 if s>>b & 1 else -1
            survives &= height>0
        assert height==1
        gain=j-len(covered)
        assert (gain>best)==survives
        if gain>best:
            gains.append(j)
            best=gain
    assert len(gains)==comb(2*r+2,r+1)//(r+2)
    if r==3:
        assert (gains[0],gains[-1],len(gains))==(15,35,14)
print("R024 independent calculation passed.")

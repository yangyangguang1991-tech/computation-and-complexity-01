"""Exhausts four-step binary tables on three sites to check duplicate quotas and the projected-event reduction."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

words=list(product(range(2),repeat=3))
events=[((0,1),(0,1),1),((0,1),(0,1),2),((1,),(1,),2),((2,0),(1,0),1)]
need=Counter()
for I,v,q in events:
    need[I,v]=max(need[I,v],q)
hits={w:[(I,v) for I,v in need if tuple(w[i] for i in I)==v] for w in words}
for path in product(words,repeat=4):
    counts=Counter(e for row in path for e in hits[row])
    a=all(sum(tuple(row[i] for i in I)==v for row in path)>=q for I,v,q in events)
    assert a==all(counts[e]>=q for e,q in need.items())
print("R033 independent calculation passed.")

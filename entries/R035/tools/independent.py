"""Checks the two-event moment identity under a four-wise independent parity law and its failure of full independence."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

full=list(product(range(2),repeat=5))
even=[row for row in full if sum(row)%2==0]
assert len(even)*2==len(full)
for I in combinations(range(5),4):
    assert len({tuple(r[i] for i in I) for r in even})==16
events=[(I,v) for I in combinations(range(5),2) for v in product(range(2),repeat=2)]
def table(rows):
    out=Counter()
    for r in rows:
        h=[e for e in events if tuple(r[i] for i in e[0])==e[1]]
        out.update(product(h,repeat=2))
    return out
A,B=map(table,(full,even))
assert A==B+B
print("R035 independent calculation passed.")

"""Checks the weighted join and disjoint-union laws directly over all exponential clock orders on five vertices."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

def law(V,E,rates):
    out=Counter()
    for order in permutations(V):
        chosen=set()
        total=sum(rates[v] for v in V)
        p=F(1)
        for v in order:
            p*=F(rates[v],total)
            total-=rates[v]
            if all(tuple(sorted((v,w))) not in E for w in chosen):
                chosen.add(v)
        out[frozenset(chosen)]+=p
    return out
A=[0,1]
B=[2,3,4]
E={(0,1),(2,3)}
r=[1,2,3,4,5]
p,q=law(A,E,r),law(B,E,r)
assert law(A+B,E,r)=={u|v:p[u]*q[v] for u in p for v in q}
J=E|set(product(A,B))
assert law(A+B,J,r)=={**{u:p[u]*F(3,15) for u in p},**{v:q[v]*F(12,15) for v in q}}
print("R002 independent calculation passed.")

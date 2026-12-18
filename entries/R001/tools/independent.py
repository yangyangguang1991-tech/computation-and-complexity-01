"""Checks the primal and dual solutions, 1,024 two-step policies and moments for 202 physical states."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

A = [(1,1,4), (4,0,0), (0,4,0), (0,0,0)]  # four times information
q = [4,3,3,0]                             # tenths
dual = [2,2,1]                            # fifths
assert [sum(w*r[k] for w,r in zip(q,A)) for k in range(3)] == [16]*3
assert max(sum(u*v for u,v in zip(dual,r)) for r in A) == 8
outcomes = list(product([-1,1],repeat=2))
def score(s, a, b):
    return [(a,b,2*a*b),(2*a,0,0),(0,2*b,0),(0,0,0)][s]  # twice score
policies = 0
for s in range(4):
    for rule in product(range(4),repeat=4):
        acc = [0]*3
        for ab,t in zip(outcomes, rule):
            for cd in outcomes:
                for j,(u,v) in enumerate(zip(score(s,*ab),score(t,*cd))):
                    acc[j] += (u+v)**2
        assert acc == [16*A[s][k]+4*sum(A[t][k] for t in rule) for k in range(3)]
        policies += 1
assert policies == 1024
# Mixtures of the maximally mixed state and one of four X-basis product states.
for h in range(202):
    a,b = outcomes[h % 4]
    weights = [201-h + 4*h*int(cd==(a,b)) for cd in outcomes]  # denominator 804
    for j in range(3):
        first = second = 0
        for (x,y),w in zip(outcomes,weights):
            for s in range(4):
                for flip,prob in [(1,3),(-1,1)] if s==0 else [(1,4)]:
                    v = score(s,flip*x,flip*y)[j]
                    first += w*q[s]*prob*v
                    second += w*q[s]*prob*v*v
        # The reported estimator is 5/4 times the doubled score.
        assert F(first*5,804*10*4*4) == F(h*[a,b,a*b][j],201)
        assert F(second*25,804*10*4*16) == F(5,2)
assert max(min(p*(240-3*r),r*(240-3*p),4*p*r)
           for p,r in product(range(61),repeat=2)) == 4*60**2//3
print("R001 independent calculation passed.")

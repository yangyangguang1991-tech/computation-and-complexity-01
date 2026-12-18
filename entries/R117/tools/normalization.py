"""An exact positive map for which unitality requires normalization."""
from fractions import Fraction as Q
from itertools import product
H=(Q(1),Q(2))
I=(Q(1),Q(1))
def phi(v):
    c=sum(x*y for x,y in zip(v,H))/5
    return tuple(c*x for x in H)
def normalized(v):
    return tuple(y/x for x,y in zip(H,phi(tuple(x*a for x,a in zip(H,v)))))
assert phi(I)!=I and phi(H)==H and normalized(I)==I
for u in product(range(-3,4),repeat=2):
    assert max(map(abs,normalized(u)))<=max(map(abs,u))
    if min(u)>=0:assert min(normalized(u))>=0
    assert phi(phi(u))==phi(u)
print("Positive rank-one projection and normalized unital map checked.")

"""Exact marginal masses and the two independent deadline functionals."""
from fractions import Fraction as Q
from itertools import product
# Aggregate all values above three into one terminal class, sufficient here.
success = {2:Q(1,4),3:Q(5,8)}
masses = {2:success[2],3:success[3]-success[2],4:1-success[3]}
assert all(x>=0 for x in masses.values()) and sum(masses.values())==1
def event(predicate):
    return sum(masses[i]*masses[j] for i,j in product(masses, repeat=2) if predicate(i,j))
assert event(lambda i,j:i<=2 and j<=3)==Q(5,32)
assert event(lambda i,j:i>2 and j>3)==Q(9,32)
assert event(lambda i,j:i+j<=5)==Q(1,4)
assert success[2]<success[3]
print("Two deadline functionals and the sum cutoff checked.")

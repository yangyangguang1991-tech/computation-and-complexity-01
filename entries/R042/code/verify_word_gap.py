"""Independent rational checks for the finite-probability obstruction in the article."""
from fractions import Fraction as F
from itertools import product
import json


def stationary_binary(n, change):
    words = {}
    for w in product((0, 1), repeat=n):
        probability = F(1,2)
        for a,b in zip(w,w[1:]):
            probability *= change if a != b else 1-change
        if probability:
            words[w] = probability
    assert sum(words.values()) == 1
    return words


def log_ratio_bounds(z):
    """Rational bounds for log((1+z)/(1-z)) from its power series."""
    assert 0 < z < 1
    terms = 12
    partial = sum(2*z**(2*j+1)/(2*j+1) for j in range(terms))
    tail = 2*z**(2*terms+1)/((2*terms+1)*(1-z*z))
    return partial, partial+tail


def copies_bound(q, r, edges=1, vertices=None):
    n=q**r
    c = edges*n**(r-1) + 4*n*(r if vertices is None else vertices)
    safe = (7*c+9)//10
    assert F(safe,c)>=F(7,10)
    lo_two, hi_two = log_ratio_bounds(F(1,3))
    lo_loss, hi_loss = log_ratio_bounds(F(1,2*c-1))
    copies = hi_two//lo_loss + 1
    assert (copies-1)*hi_loss <= lo_two and copies*lo_loss > hi_two
    return {"q":q,"r":r,"rounds":n,"C":c,"sufficient_copies":safe,
            "least_copies_from_gap":copies}


def verify():
    parameters = [F(i,8) for i in range(9)]
    four = {a:stationary_binary(4,a) for a in parameters}
    return_errors = {a:sum(prob for w,prob in stationary_binary(5,a).items() if w[0]!=w[4])
                     for a in parameters}
    checked = 0
    for a,b in product(parameters,repeat=2):
        failure = sum(p*q for x,p in four[a].items() for y,q in four[b].items() if len(set(zip(x,y))) < 4)
        assert failure >= F(1,4+4*4*2)
        for c in (a,b):
            assert min(c,1-c) <= return_errors[c] <= 2*failure
        checked += 1
    # A triangle has no exact binary 4-round schedule even with unrestricted memory.
    words = ['01','0011','0110','000111','001011','00010111']
    cases = 0
    smallest = F(1)
    for sample in product(words, repeat=3):
        lengths = [len(w) for w in sample]
        errors = 0
        for phases in product(*(range(n) for n in lengths)):
            data = [tuple(w[(s+t)%len(w)] for t in range(4)) for w,s in zip(sample,phases)]
            if any(len(set(zip(data[i],data[j])))<4 for i,j in ((0,1),(0,2),(1,2))):
                errors += 1
        delta = F(errors,lengths[0]*lengths[1]*lengths[2])
        assert delta >= F(1,3*4+2*(4-1)*3)
        smallest = min(smallest,delta)
        cases += 1
    h = F(7,10)
    assert 1+h+h*h/2+h**3/6 > 2
    return {"rational_markov_pairs":checked,"periodic_triangle_rules":cases,
            "smallest_failure_in_triangle_sample":str(smallest),
            "finite_replication_bounds":[copies_bound(q,r) for q,r in ((2,3),(2,4),(2,5),(3,2),(3,3),(3,4),(4,2))]}


if __name__ == "__main__":
    print(json.dumps(verify(),indent=2,sort_keys=True))


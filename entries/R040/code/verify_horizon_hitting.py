"""Exact finite-horizon path counts under each globally optimal assignment."""

from fractions import Fraction as F
from itertools import combinations, product
import json


def path_tail(p,q,target,rounds):
    states = [v for v in product(range(3),repeat=2) if v != target]
    matrix = [[p[(j-i)%3]*q[(l-k)%3] for j,l in states] for i,k in states]
    paths = [1]*8
    scale = sum(p)*sum(q)
    denominator = 9
    yield F(1)
    for _ in range(rounds):
        yield F(sum(paths),denominator)
        paths = [sum(a*b for a,b in zip(row,paths)) for row in matrix]
        denominator *= scale


def formula(n):
    k,r = divmod(n,3)
    if k == 0:
        return 1-F(r,9)
    return F(2,3)*F(5,8)**(k-1)*(1-F(r,8))


def check():
    horizon = 90
    exact = [formula(n) for n in range(horizon+1)]
    clocks = [(0,1,0),(0,0,1)]
    coins = [tuple(int(i in pair) for i in range(3)) for pair in combinations(range(3),2)]
    pairs = list(product(clocks,coins))+list(product(coins,clocks))
    targets = list(product(range(3),repeat=2))
    for p,q in pairs:
        for w in targets:
            assert list(path_tail(p,q,w,horizon)) == exact
    mean = sum(exact[:3])+sum(exact[3:6])/(1-F(5,8))
    assert mean == F(22,3)
    competitor = list(path_tail((0,1,1),(1,0,3),(0,0),6))
    for w in targets:
        assert list(path_tail((0,1,1),(1,0,3),w,6)) == competitor
    assert exact[4]-competitor[4] == F(5,576)
    assert exact[5]-competitor[5] == F(59,18432)
    assert exact[6] < competitor[6]
    return dict(ordered_optimal_pairs=len(pairs), targets=len(targets), horizons=horizon+1,
                exact_comparisons=len(pairs)*len(targets)*(horizon+1),mean=str(mean),
                optimal_first_seven=[str(x) for x in exact[:7]],
                competitor_first_seven=[str(x) for x in competitor],
                finite_improvements=[str(exact[n]-competitor[n]) for n in (4,5)])


if __name__ == "__main__":
    print(json.dumps(check(),indent=2))

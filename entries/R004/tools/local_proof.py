"""Exhaust the independent exponential clock orders on the five-site path."""
from fractions import Fraction as F
from itertools import permutations


if not __debug__:
    raise SystemExit('Run with assertions enabled.')

def distribution(t):
    rates = (1, 1, t, 1, 1)
    out = {}
    for order in permutations(range(5)):
        left = sum(rates)
        prob = F(1)
        chosen = set()
        for u in order:
            prob *= rates[u] / left
            left -= rates[u]
            if not ({u - 1, u + 1} & chosen):
                chosen.add(u)
        key = tuple(sorted(chosen))
        out[key] = out.get(key, F(0)) + prob
    return out


for t in map(F, ('1/100', '1/10', '1/2', '1', '2', '10')):
    law = distribution(t)
    assert sum(law.values()) == 1 and len(law) == 4
    tv = sum(abs(p - F(1, 4)) for p in law.values()) / 2
    assert tv == t * (3 * t + 10) / (4 * (t + 2) * (t + 4))
print('Six exact rate choices, 120 orders per choice.')

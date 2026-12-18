"""Classify all periods. The list of moduli ranges over all tight calendars and queries."""
from argparse import ArgumentParser
from itertools import product
from math import prod
import json


def factor(n):
    if type(n) is not int or n < 1:
        raise ValueError("the period must be a positive integer")
    result = {}
    p = 2
    while p*p <= n:
        while n % p == 0:
            result[p] = result.get(p, 0)+1
            n //= p
        p = 3 if p == 2 else p+2
    if n > 1:
        result[n] = 1
    return result


def blocks(n):
    """Three mutually coprime composite divisors of n, each split as (step, length)."""
    fac = factor(n)
    pairs = [(p,p) for p,e in fac.items() if e >= 2]
    alone = [p for p,e in fac.items() if e == 1]
    pairs.extend(zip(alone[::2],alone[1::2]))
    return pairs[:3] if len(pairs) >= 3 else []


def analyze(n):
    fac = factor(n)
    w = sum(min(2,e) for e in fac.values())
    stops = [n]
    if w >= 6:
        for remaining in product(*(range(e+1) for e in fac.values())):
            if sum(min(2,r) for r in remaining) >= 6:
                stops.append(prod(p**(a-r) for (p,a),r in zip(fac.items(), remaining)))
    return dict(period=n, prime_powers=list(fac.items()), weight=w,
                all_calendars_decode=w<=5, terminal_moduli=sorted(stops),
                base_blocks=blocks(n))


def report(bound=100000):
    first = {}
    counts = {}
    for n in range(1,bound+1):
        row = analyze(n)
        s = len(row["prime_powers"])
        if not row["all_calendars_decode"]:
            first.setdefault(s,n)
            counts[s] = counts.get(s,0)+1
        assert bool(row["base_blocks"]) == (row["terminal_moduli"][0] == 1 and n > 1)
    cases = (1,210,420,630,660,780,840,899,900,1260,2310,2520,4620,5400,27720,30030,360360)
    return dict(bound=bound, first_by_prime_count=first, bad_by_prime_count=counts,
                examples=[analyze(n) for n in cases])


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("n",type=int,nargs="?")
    args = cli.parse_args()
    print(json.dumps(report() if args.n is None else analyze(args.n),indent=2))

"""Finite audit for shared prime digits. Standard library only. Writes JSON to stdout.

For each ordered profile q, compare three sets of admissible sites:
1. the Hall capacity test for (q, d),
2. every tuple of divisors r_i of q_i, grouped by d,
3. every assignment of each original prime digit to a site, with all cuts.
A full decode d=N is always available and is excluded from the early-stop counts.
This audit checks the arithmetic equivalences, not the analytic theorem about masks.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import factorial, prod
import json


@lru_cache(None)
def factors(n):
    out = []
    p = 2
    while p*p <= n:
        a = 0
        while n % p == 0:
            n //= p
            a += 1
        if a:
            out.append((p, a))
        p += 1
    if n > 1:
        out.append((n, 1))
    return tuple(out)


@lru_cache(None)
def divisors(n):
    out = [1]
    for p, a in factors(n):
        out = [x*p**j for j in range(a+1) for x in out]
    return tuple(sorted(out))


def profiles(n, k):
    if k == 1:
        yield (n,)
        return
    for x in divisors(n):
        for rest in profiles(n//x, k-1):
            yield (x,) + rest


@lru_cache(None)
def owner_words(multiplicities):
    if not any(multiplicities):
        return ((),)
    out = []
    for i, a in enumerate(multiplicities):
        if a:
            tail = list(multiplicities)
            tail[i] -= 1
            for rest in owner_words(tuple(tail)):
                out.append((i,) + rest)
    return tuple(out)


@lru_cache(None)
def denominator(n):
    return prod(factorial(e) for _, e in factors(n))


def hall(q, n, d):
    possible = 0
    naive = 0
    axes = factors(n//d)
    for i, x in enumerate(q):
        left = {p for p, _ in axes if x % p == 0}
        right = {p for p, _ in axes if (n//x) % p == 0}
        if min(len(left), len(right)) < 3:
            continue
        naive |= 1 << i
        shared = sum(e >= 2 and p in left and p in right for p, e in axes)
        if len(left | right) + shared >= 6:
            possible |= 1 << i
    return possible, naive


def audit(q):
    n, k = prod(q), len(q)
    fac = factors(n)
    divs = divisors(n)
    allowed, relaxed = {}, {}
    for d in divs:
        allowed[d], relaxed[d] = hall(q, n, d)

    # Direct divisors, without assigning individual prime levels.
    pivots = defaultdict(int)
    expect = {}
    for r in product(*(divisors(x) for x in q)):
        m = prod(r)
        d = n//m
        mask = 0
        for i, x in enumerate(r):
            if len(factors(x)) >= 3 and len(factors(m//x)) >= 3:
                mask |= 1 << i
        pivots[d] |= mask
        # Number of orderings of the consumed levels and the remaining levels.
        numerator = denominator(d)*denominator(m)
        divisor = prod(denominator(x//y)*denominator(y) for x, y in zip(q, r))
        assert numerator % divisor == 0
        expect[r] = (mask, numerator//divisor)
    assert dict(pivots) == allowed, (q, pivots, allowed)

    # Direct assignments, including every possible owner at each low level.
    words = [owner_words(tuple(dict(factors(x)).get(p, 0) for x in q)) for p, _ in fac]
    obtained = defaultdict(int)
    hits = Counter()
    profiles_checked = 0
    admissible = 0
    cuts = list(product(*(range(e+1) for _, e in fac)))
    for ownership in product(*words):
        profiles_checked += 1
        for cut in cuts:
            r = [1]*k
            low = [0]*k
            for (p, e), word, h in zip(fac, ownership, cut):
                if h < e:
                    low[word[h]] += 1
                for i in word[h:]:
                    r[i] *= p
            eligible = 0
            for i, c in enumerate(low):
                if c >= 3:
                    other = sum(any(j != i for j in word[h:]) for word, h in zip(ownership, cut))
                    if other >= 3:
                        eligible |= 1 << i
            r = tuple(r)
            hits[r] += 1
            obtained[r] |= eligible
            admissible += int(bool(eligible))
    assert {r: (obtained[r], count) for r, count in hits.items()} == expect, q
    assert profiles_checked*len(divs) == sum(hits.values())
    early = [d for d in divs if allowed[d]]
    stat = dict(profiles=1, assignments=profiles_checked, divisor_tests=len(divs),
                residual_allocations=len(expect), assignment_tests=sum(hits.values()),
                admissible_assignment_tests=admissible, early_pairs=len(early),
                profiles_with_early_stop=int(bool(early)),
                false_positives_without_capacity=sum(bool(relaxed[d]) and not allowed[d] for d in divs))
    return stat, early + [n]


def series(n, k):
    total = Counter()
    for q in profiles(n, k):
        total.update(audit(q)[0])
    digits = sum(e for _, e in factors(n))
    assert total['assignments'] == k**digits
    return dict(n=n, k=k, **total)


def main():
    rows = [series(900, k) for k in range(1, 7)]
    rows += [series(n, 4) for n in (1260, 4620, 30030)]
    rows += [series(10800, 3), series(324000, 2)]
    aggregate = Counter()
    for row in rows:
        aggregate.update({key: value for key, value in row.items() if key not in ('n', 'k')})
    examples = []
    for q in ((1,), (30, 30), (6, 10, 15), (30, 2, 3, 5), (30, 42),
              (30, 6, 7), (60, 6, 10, 1), (6, 35, 143), (60, 119, 11, 13),
              (90, 120), (180, 84, 55), (120, 2700)):
        stat, stops = audit(q)
        examples.append(dict(q=q, terminals=stops, **stat))
    return dict(scope="ordered profiles including ones; totals exclude separately listed examples",
                rows=rows, totals=dict(aggregate), examples=examples)


if __name__ == '__main__':
    print(json.dumps(main(), sort_keys=True, separators=(',', ':')))

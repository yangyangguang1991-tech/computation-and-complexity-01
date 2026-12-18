"""Exact checks for the Pauli sampling and finite-capacity results. Python 3.10+, stdlib."""
from collections import Counter, defaultdict, deque
from fractions import Fraction
from itertools import product
from math import comb, log, prod
import json


def compositions(n, parts):
    if parts == 1:
        yield (n,)
    else:
        for first in range(n + 1):
            for rest in compositions(n - first, parts - 1):
                yield (first,) + rest


def multinomial(counts):
    remaining = sum(counts)
    value = 1
    for count in counts:
        value *= comb(remaining, count)
        remaining -= count
    return value


def max_flow(arcs, source, sink):
    residual = defaultdict(dict)
    for a, b, cap in arcs:
        residual[a][b] = residual[a].get(b, 0) + cap
        residual[b].setdefault(a, 0)
    value = 0
    while True:
        parent = {source: None}
        queue = deque([source])
        while queue and sink not in parent:
            a = queue.popleft()
            for b, cap in residual[a].items():
                if cap and b not in parent:
                    parent[b] = a
                    queue.append(b)
        if sink not in parent:
            cut = sum(c for a, b, c in arcs if a in parent and b not in parent)
            assert value == cut
            return value
        b, delta = sink, None
        while b != source:
            a = parent[b]
            delta = residual[a][b] if delta is None else min(delta, residual[a][b])
            b = a
        b = sink
        while b != source:
            a = parent[b]
            residual[a][b] -= delta
            residual[b][a] += delta
            b = a
        value += delta


def flow_bound(n, weights, edges, bad):
    q, base = len(weights), sum(weights)
    row_weight = tuple(x * y for x in weights for y in weights)
    pair = Counter()
    for t in compositions(n, q * q):
        if bad(t):
            left = tuple(sum(t[a*q:(a+1)*q]) for a in range(q))
            right = tuple(sum(t[b::q]) for b in range(q))
            pair[left, right] += multinomial(t) * prod(w ** v for w, v in zip(row_weight, t))
    marg = {t: multinomial(t) * prod(w ** v for w, v in zip(weights, t)) * base**n
            for t in compositions(n, q)}
    arcs = []
    for u in sorted({u for u, _ in edges}):
        arcs.extend(('source', ('left', u, t), p) for t, p in marg.items())
    for v in sorted({v for _, v in edges}):
        arcs.extend((('right', v, t), 'sink', p) for t, p in marg.items())
    for u, v in edges:
        arcs.extend((('left', u, a), ('right', v, b), p) for (a, b), p in pair.items())
    return Fraction(max_flow(arcs, 'source', 'sink'), base ** (2*n))


def direct_failure(n, weights, edges, bad):
    q, base = len(weights), sum(weights)
    words = list(product(range(q), repeat=n))
    word_weight = [prod(weights[a] for a in w) for w in words]
    all_words = set(range(len(words)))
    good = []
    for a in words:
        choices = set()
        for j, b in enumerate(words):
            cells = [0] * (q*q)
            for x, y in zip(a, b):
                cells[x*q+y] += 1
            if not bad(cells):
                choices.add(j)
        good.append(choices)
    left = sorted({u for u, _ in edges})
    right = sorted({v for _, v in edges})
    success = 0
    for choice in product(range(len(words)), repeat=len(left)):
        terms = []
        for v in right:
            candidates = all_words.copy()
            for u, i in zip(left, choice):
                if (u, v) in edges:
                    candidates.intersection_update(good[i])
            terms.append(sum(word_weight[i] for i in candidates))
        success += prod(word_weight[i] for i in choice) * prod(terms)
    return 1 - Fraction(success, base ** (n*(len(left)+len(right))))


def pauli_star(n, leaves):
    def complete(w):
        return 3**w - 3*(2**w) + 3 - int(w == 0)
    terms = ((multinomial(t), prod(complete(w) for w in t)) for t in compositions(n, 3))
    return Fraction(sum(count * good**leaves for count, good in terms), 3**(n*(1+leaves)))


def pauli_matching(n, edges):
    one = sum((-1)**j * comb(9, j) * (9-j)**n for j in range(10))
    return Fraction(one, 9**n)**edges


def overlap_audit():
    # Two triples share two sites, and the common pair has a nontrivial row type.
    n = 3
    words = list(product(range(2), repeat=n))
    def joint(columns):
        bins = [0] * (2**len(columns))
        for row in zip(*columns):
            i = 0
            for x in row:
                i = 2*i + x
            bins[i] += 1
        return tuple(bins)
    marg = Counter(joint(w) for w in product(words, repeat=2))
    triple = Counter(joint(w) for w in product(words, repeat=3))
    observed = Counter((joint((a, b, c)), joint((a, b, d)))
                       for a, b, c, d in product(words, repeat=4))
    comparisons = 0
    for a, w in triple.items():
        ma = tuple(a[2*i] + a[2*i+1] for i in range(4))
        for b, v in triple.items():
            mb = tuple(b[2*i] + b[2*i+1] for i in range(4))
            predicted = Fraction(w*v, marg[ma]) if ma == mb else 0
            assert observed[a, b] == predicted
            comparisons += 1
    return dict(row_assignments=2**(4*n), type_pair_comparisons=comparisons)


def relative_entropy(u):
    return u*log(3*u) + (1-u)*log(1.5*(1-u))


def phase(a):
    c, b = log(9/8), log(3/2)
    if a >= relative_entropy(.25)/c:
        return 1/c
    lo, hi = .25, 1/3
    for _ in range(65):
        mid = (lo+hi)/2
        d = relative_entropy(mid)
        if d/(d+b*mid) > a:
            lo = mid
        else:
            hi = mid
    u=(lo+hi)/2
    return 1/(relative_entropy(u)+b*u) if a else 3/b


def main():
    cases = []
    square = [(0,0),(0,1),(1,0),(1,1)]
    path = [(0,0),(0,1),(1,1)]
    for n, w, es, tag, rule in [
        (4,(1,1),square,'binary-all-four',lambda t: 0 in t),
        (6,(1,1),path,'binary-all-four',lambda t: 0 in t),
        (4,(2,1),square,'Pauli-XX',lambda t: t[3] == 0),
        (6,(2,1),path,'Pauli-XX-twice',lambda t: t[3] < 2),
    ]:
        f = flow_bound(n,w,es,rule)
        failure = direct_failure(n,w,es,rule)
        assert f/(f+3) <= failure <= min(1,f)
        cases.append(dict(rows=n,edges=es,test=tag,capacity=str(f),failure=str(failure)))
    pauli = []
    for n in (9,12,18):
        for m in (1,3):
            st, ma = pauli_star(n,m), pauli_matching(n,m)
            assert m != 1 or st == ma
            if n == 9:
                cap = flow_bound(n,(1,1,1),[(0,i) for i in range(m)],lambda t: 0 in t)
                assert cap/(cap+3) <= 1-st <= min(1,cap)
            pauli.append(dict(rows=n,edges=m,star_success=str(st),matching_success=str(ma)))
    rec = dict(flow_checks=cases,pauli_exact=pauli,shared_pair_in_triples=overlap_audit(),
               matching_constant=1/log(9/8),star_constant=3/log(3/2),
               transition=relative_entropy(.25)/log(9/8),
               biregular_constants={str(a):phase(a) for a in (0,.01,.05,.10,.14,.50,1)})
    print(json.dumps(rec,indent=2))


if __name__ == '__main__':
    main()

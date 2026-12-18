"""Independent finite checks of the three-prime theorem: exact covers and all greedy paths."""
from collections import Counter
from itertools import combinations
from math import gcd, prod
from random import Random
import json

from period_divisors import Certificate, factors
from decoder_decoder import attainable_moduli, prepend, query
from decoder_obstruction import generate
from decoder_samples import cascade, distributed


def normalized_tilings():
    # For each cardinality split of 30, put 0 in both factors and the smaller one first.
    n = 30
    full = (1 << n) - 1
    output = []
    for size in (1,2,3,5):
        tested = solutions = primitive_pairs = 0
        for tail in combinations(range(1,n), size-1):
            tested += 1
            a = (0,*tail)
            lifts = [sum(1 << ((x+y) % n) for x in a) for y in range(n)]
            spans_a = gcd(n,*a) == 1

            def extend(bits, divisor):
                nonlocal solutions, primitive_pairs
                if bits == full:
                    solutions += 1
                    primitive_pairs += int(spans_a and divisor == 1)
                    return
                gap = full ^ bits
                first = (gap & -gap).bit_length()-1
                # Exactly one selected translate in a successful completion contains the first hole.
                for x in a:
                    y = (first-x) % n
                    if not bits & lifts[y]:
                        extend(bits | lifts[y],gcd(divisor,y))

            extend(lifts[0], n)
        assert primitive_pairs == 0 and solutions > 0
        output.append({"sizes":[size,n//size],"smaller_sets":tested,"normalized_pairs":solutions,
                       "both_primitive":primitive_pairs})
    return output


def all_ends(n, hits, target):
    # Recompute every possible move by scanning the actual local positions.
    # The supplied target is used only to choose the correct residue after a verified move.
    pending, seen, terminals = [1],set(),set()
    arcs = 0
    while pending:
        m = pending.pop()
        if m in seen:
            continue
        seen.add(m)
        current = [[x for x in positions if (x-target) % m == 0] for positions in hits]
        assert all(current)
        children = set()
        for p in factors(n//m):
            for values in current:
                if len({x % (m*p) for x in values}) == 1:
                    children.add(m*p)
        if not children:
            terminals.add(m)
        arcs += len(children)
        pending.extend(children)
    return sorted(terminals),len(seen),arcs


def challenge(data, expected, times, rng):
    words, alphabets = data["words"],data["alphabets"]
    n = prod(alphabets)
    proof = Certificate(alphabets,words)
    assert not proof.reason
    buckets = []
    for word,q in zip(words,alphabets):
        indexed = [[] for i in range(q)]
        for t in range(n):
            indexed[word[t % len(word)]].append(t)
        buckets.append(indexed)
    tally = Counter()
    for t in times:
        phase = [rng.randrange(-n,n+1) for w in words]
        labels = [w[(t+s)%len(w)] for w,s in zip(words,phase)]
        hits = [[(x-s)%n for x in table[y]] for table,y,s in zip(buckets,labels,phase)]
        assert set.intersection(*(set(block) for block in hits)) == {t}
        ends,states,arcs = all_ends(n,hits,t)
        result = query(proof,phase,labels)
        assert ends == [expected] and result["modulus"] == expected
        assert result["residue"] == t % expected
        assert result["status"] == ("decoded" if expected == n else "stalled")
        if expected != n:
            pairs = {(entry["site"],entry["prime"]):entry["two_digits"] for entry in result["obstruction"]}
            assert len(pairs) == len(words)*len(factors(n//expected))
            for (i,p), choices in pairs.items():
                digits = {(x//expected)%p for x in hits[i] if x%expected == t%expected}
                assert len(set(choices)) == 2 and set(choices) <= digits
        tally.update(queries=1,reachable_nodes=states,arcs=arcs)
    return {"horizon":n,"alphabets":alphabets,"terminal":expected,**tally}


def run():
    rng = Random(46001212)
    checks = []
    checks.append(challenge(cascade(),450,range(450),rng))
    checks.append(challenge(distributed(),1,range(900),rng))
    checks.append(challenge(generate(2,3,5),1,range(900),rng))
    primes = (2,3,5)
    pure = {"alphabets":[2,3,5,2,3,5],
            "words":[[i//m for i in range(m*p)] for m in (1,2,3,5) for p in primes if m==1 or m==p]}
    checks.append(challenge(pure,900,range(900),rng))
    for d in attainable_moduli(5400):
        if d == 5400:
            obj = {"alphabets":[8,27,25],"words":[list(range(a)) for a in [8,27,25]]}
        else:
            obj = prepend(generate(2,3,5,6//d),d)
        checks.append(challenge(obj,d,rng.sample(range(5400),60),rng))
    for p,q,r,lift in [(2,3,7,1),(3,5,7,1),(2,3,5,7)]:
        data = generate(p,q,r,lift)
        checks.append(challenge(data,1,rng.sample(range(data["horizon"]),28),rng))
    for alphabets,words in [([],[]),([1],[[0,0,0]])]:
        cert = Certificate(alphabets,words)
        assert query(cert,[0]*len(words),[0]*len(words))["modulus"] == 1
    return {"cyclic_30":normalized_tilings(),"all_paths":checks,
            "total_queries":sum(c["queries"] for c in checks),
            "total_reachable_nodes":sum(c["reachable_nodes"] for c in checks),
            "total_arcs":sum(c["arcs"] for c in checks)}


if __name__ == "__main__":
    print(json.dumps(run(),indent=2,sort_keys=True))

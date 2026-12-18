"""Exact word-level, finite-field and half-period checks for the word theorems."""
from collections import Counter
from hashlib import sha256
from itertools import permutations, product
import json

from word_clocks import even_rows, level_clock, minimum_span, odd_rows, pair_word, prime_level


def windows(w, k):
    return [tuple(w[(i+j) % len(w)] for j in range(k)) for i in range(len(w))]


def complete_columns(w, q):
    m = len(w) // q
    alphabet = set(range(q))
    return len(w) % q == 0 and all(set(w[j::m]) == alphabet for j in range(m))


def linear_span(w, p):
    # In the prime-power periodic case the minimal polynomial is a power of E-I.
    v = w.copy()
    k = 0
    while any(v):
        v = [(v[(i+1) % len(v)]-x) % p for i,x in enumerate(v)]
        k += 1
        assert k <= len(w)
    return k


def berlekamp_massey(sequence, p):
    c, b = [1], [1]
    length, shift, old = 0, 1, 1
    for i, x in enumerate(sequence):
        delta = (x + sum(c[j]*sequence[i-j] for j in range(1,length+1))) % p
        if delta == 0:
            shift += 1
            continue
        saved = c.copy()
        multiple = delta * pow(old, -1, p) % p
        c += [0] * max(0, len(b)+shift-len(c))
        for j, v in enumerate(b):
            c[j+shift] = (c[j+shift] - multiple*v) % p
        if 2*length <= i:
            length, b, old, shift = i+1-length, saved, delta, 1
        else:
            shift += 1
    return length


def validate_shift_clock(p, d):
    w, coeff = prime_level(p, d)
    assert len(w) == p**d and complete_columns(w, p)
    m = p**(d-1)
    assert all((w[(i+m) % len(w)]-w[i]) % p == 1 for i in range(len(w))) or d == 1 or (p,d)==(2,2)
    span = minimum_span(w)
    expect = d if d == 1 or (p,d) == (2,2) else d+1
    assert span == expect
    assert berlekamp_massey(w*2, p) == m+1
    if len(w) <= 350:
        assert linear_span(w,p) == m+1
    if coeff:
        s = d-1
        diff = [(w[(i+1) % len(w)]-v) % p for i,v in enumerate(w)]
        for i in range(len(w)):
            history = [diff[(i-k) % len(w)] for k in range(s+1, 0, -1)]
            base = sum(a*b for a,b in zip(coeff,history[1:])) % p
            predicted = 1 if all(x == 1 for x in history[1:]) and history[0] != 1 else base
            assert predicted == diff[i]
    return {"p":p,"depth":d,"period":len(w),"observed":span,"affine":m,"linear":m+1,"coefficients":coeff}


def check_pair_schedules():
    samples = {}
    direct_phases = 0
    for q in range(2,81):
        w = pair_word(q)
        assert len(w) == q*q and complete_columns(w,q)
        span = minimum_span(w)
        assert span == (3 if q in (3,4) else 2)
        if q >= 5 and (q % 2 or q % 4 == 0):
            rows = odd_rows(q) if q % 2 else even_rows(q)
            expected = list(range(q))
            assert all(sorted(r) == expected for r in rows)
            assert all(sorted(r[x] for r in rows) == expected for x in expected)
        if q <= 20:
            for d in range(q):
                assert len({((t+d) % q,x) for t,x in enumerate(w)}) == q*q
                direct_phases += 1
        samples[str(q)] = sha256(bytes(w)).hexdigest()
    return {"sizes":len(samples),"direct_relative_phases":direct_phases,"word_sha256":samples}


def ternary_columns(depth):
    q, m = 3, 3**(depth-1)
    identity = (0,1,2)
    perms = list(permutations(range(q)))
    columns = [identity]   # Normalize the first column by a single relabelling.
    complete = 0
    prefixes = 0

    def visit(occupied):
        nonlocal prefixes, complete
        prefixes += 1
        if len(columns) == m:
            w = [col[j] for j in range(q) for col in columns]
            if len(set(windows(w,depth))) == len(w):
                complete += 1
            return
        for candidate in perms:
            columns.append(candidate)
            new = 0
            if len(columns) >= depth:
                for j in range(q):
                    x = 0
                    for col in columns[-depth:]:
                        x = q*x + col[j]
                    new |= 1 << x
            if not new & occupied:
                visit(occupied|new)
            columns.pop()

    visit(0)
    assert complete == 0
    return {"depth":depth,"normalized_unpruned":6**(m-1),"valid":complete,"visited_prefixes":prefixes}


def quaternary_cycle_systems():
    n = 4
    perms = list(permutations(range(n)))
    counts = Counter()
    full = (1 << 16)-1
    for rules in product(perms, repeat=n):
        i = 0
        seen = 0
        w = []
        while not (seen >> i & 1):
            seen |= 1 << i
            a,b = divmod(i,n)
            w.append(b)
            i = n*b + rules[b][a]
        if seen != full:
            continue
        bands = []
        for j in range(1,5):
            h = 2**(j-1)
            if any(Counter(w[s::2*h]) != Counter(w[s+h::2*h]) for s in range(h)):
                bands.append(j)
        counts[','.join(map(str,bands))] += 1
    assert counts == {'1,2,3,4':18720,'2,3,4':2016}
    return {"local_permutation_systems":24**4,"de_bruijn_necklaces":sum(counts.values()),"band_counts":dict(counts)}


def inspect_phases(p, r):
    words = [level_clock(p,d) for d in range(1,r+1)]
    n = p**r
    assert all(complete_columns(w,p) for w in words)
    count = 0
    # Fixing the highest phase to zero uses only a common cyclic time translation.
    for initial in product(*(range(len(w)) for w in words[:-1])):
        phases = (*initial,0)
        tuples = {tuple(w[(t+s)%len(w)] for w,s in zip(words,phases)) for t in range(n)}
        assert len(tuples) == n
        count += 1
    return {"p":p,"r":r,"all_relative_phases":count,"spans":[minimum_span(w) for w in words]}


def thresholds():
    rows = []
    for q,r in [(2,3),(3,2),(3,3),(4,2)]:
        n = q**r
        denominator = n**(r-1)+4*n*r
        power = 1
        while 2*(denominator-1)**power >= denominator**power:
            power += 1
        rows.append({"q":q,"r":r,"denominator":denominator,"replicas_sufficient_for_median_above_counting_limit":power})
    return rows


if __name__ == "__main__":
    profiles = [validate_shift_clock(p,d) for p,depth in [(2,10),(3,5),(5,4),(7,3),(11,2)] for d in range(1,depth+1)]
    result = {"registers":profiles,"pair_construction":check_pair_schedules(),
              "ternary_columns":[ternary_columns(2),ternary_columns(3)],
              "quaternary":quaternary_cycle_systems(),
              "prime_phase_tests":[inspect_phases(p,r) for p,r in [(2,2),(2,3),(2,4),(2,5),(3,3),(3,4),(5,2)]],
              "rounding":thresholds()}
    print(json.dumps(result,indent=2,sort_keys=True))


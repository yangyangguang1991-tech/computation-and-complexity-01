"""Exact regression checks for #69. Standard Python 3.10+, no dependencies.
Run python deadline_check.py to print the JSON report. Supply --write to save it.
All algebra, entropy comparisons and probability sums use integer arithmetic.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
import json
from math import prod
from pathlib import Path
import sys


# Sparse Z[u,v] polynomials. Coordinates are row-major local matrix entries.
def poly(x):
    if isinstance(x, dict):
        return x
    return {"": x} if x else {}


def dot(x, y):
    terms = Counter()
    for a, b in zip(x, y, strict=True):
        for word, c in poly(a).items():
            for tail, d in poly(b).items():
                terms["".join(sorted(word+tail))] += c*d
    return {w: c for w, c in terms.items() if c}


def tensor(x, y):
    return [dot((a,), (b,)) for a in x for b in y]


def unit_minor(rows, pivots):
    for i, row in enumerate(rows):
        assert row[pivots[i]] == {"": 1}
        assert not any(row[j] for j in pivots[i+1:])


def cohen():
    # u=sqrt(Q), v=sqrt(epsilon). Vector coordinates ordered 00,01,10,11.
    P, E, F, J = basis = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    I = (1, 0, 0, 1)
    Z = (1, 0, 0, -1)
    def D(letter):
        return ({letter: 1}, 0, 0, 1)
    def R(letter):
        return (1, 0, 0, {letter: -1})
    support = [tensor(I, P), tensor(P, D("v")), tensor(D("u"), E), tensor(E, I)]
    # A local projective test divides each vector by its Euclidean norm.
    tests = [(J, J), (Z, R("v")), (R("u"), E), (E, Z), (E, E)]
    tests += [(F, x) for x in basis] + [(x, F) for x in basis if x != F]
    complement = [tensor(a, b) for a, b in tests]
    assert len(complement) == 12
    assert all(not dot(r, t) for r in support for t in complement)
    support_pivots = [12, 3, 13, 7]
    test_pivots = [15, 0, 1, 4, 5, 8, 9, 10, 11, 2, 6, 14]
    assert sorted(support_pivots + test_pivots) == list(range(16))
    unit_minor(support, support_pivots)
    unit_minor(complement, test_pivots)
    return dict(ring="Z[sqrt(Q),sqrt(epsilon)]", zero_inner_products=48,
                rank_S=4, rank_perp=12, triangular_determinants=[1, 1],
                support_pivots_zero_based=support_pivots,
                complement_pivots_zero_based=test_pivots)


def sampling(k, weights):
    # Bit masks f mark hypothetical failures in all k coordinates.
    # Enumerate all independent Bernoulli(1/2) selections of the tested set.
    total = (1 << k)*sum(weights)
    mass = faults = left = 0
    passed_by_mask = [0]*(1 << k)
    for f, w in enumerate(weights):
        count = missed = 0
        n = f.bit_count()
        for tested in range(1 << k):
            if tested & f:
                continue
            passed_by_mask[tested] += w
            count += 1
            missed += k-tested.bit_count()
        assert count == 1 << (k-n)
        assert 2*missed == (k+n)*count
        mass += w*count
        faults += w*n*count
        left += w*missed
    assert 0 < mass <= total
    assert sum(passed_by_mask) == mass
    assert 2*left == k*mass + faults >= k*mass
    # E_K[p_K log(1/p_K)] <= p log(1/p), with 0 log 0 = 0.
    power = mass**mass
    assert (prod(x**x for x in passed_by_mask if x) << (k*mass)) >= power
    # p * 2**E_pass[N] <= 1, clearing integer denominators exactly.
    lhs, rhs = power << faults, total**mass
    assert lhs <= rhs
    return int(0 < faults < k*mass and lhs < rhs)


def conditioned(k, m, seed):
    # Arbitrary local Bernoulli kernels with probabilities in {0,1/2,1}.
    # The last two messages are the two local outcomes of one joint test.
    # Both outcomes use the pre-test transcript. Failure means both are one.
    full = 1 << (2*k+m)
    rows = Counter()
    for pair in product((0, 1), repeat=2*k):
        A, B = pair[:k], pair[k:]
        def visit(hist, w):
            j = len(hist)
            if j == m:
                if hist[-2:] != (1, 1):
                    rows[pair+hist] = w
                return
            x = (A if (j % 2 == 0) else B) if j < m-2 else (A if j == m-2 else B)
            prefix = hist[:m-2]
            t = sum(b << i for i, b in enumerate(prefix))
            z = sum(b << i for i, b in enumerate(x))
            r = (z*z + (seed+j+1)*z + (1+seed*z)*t + seed + j) % 3
            for answer, weight in enumerate((2-r, r)):
                if weight:
                    visit(hist+(answer,), w*weight)
        visit((), 1)
    return rows, full


def check_cost(k, m, seed):
    rows, full = conditioned(k, m, seed)
    n = sum(rows.values())
    assert 0 < n <= full
    A, B = tuple(range(k)), tuple(range(k, 2*k))
    H = [tuple(range(2*k, 2*k+j)) for j in range(m+1)]
    C = [A[:i]+B[i+1:] for i in range(k)]

    # exp(n H_W(X)) is rational, as W has integer counts with denominator n.
    @lru_cache(None)
    def entropy(ids):
        counts = Counter()
        for row, w in rows.items():
            counts[tuple(row[j] for j in ids)] += w
        return Fraction(n**n, prod(w**w for w in counts.values()))

    def h(ids, given):
        return entropy(tuple(sorted(ids+given)))/entropy(tuple(sorted(given)))

    def information(x, y, given):
        return h(x, given)/h(x, y+given)

    def defect(x, hist):
        return h(x, hist)/prod(h((i,), c+hist) for i, c in zip(x, C))

    def projected(x, y, given):
        # exp(n inf_P D(W||P)) for protocol kernels with uniform independent
        # inputs, averaged inside the exponent over the side variable given.
        value = Fraction(1 << (n*(len(x)+len(y))), 1)/h(x+y, given)
        for j in range(m):
            sender_A = (j % 2 == 0) if j < m-2 else j == m-2
            u, v = (x, y) if sender_A else (y, x)
            value *= information(v, (2*k+j,), given+H[j]+u)
        return value

    K = [defect(A, t) for t in H]
    assert K == [defect(B, t) for t in H]
    assert K[-1] == information(A, B, H[-1]) == 1
    joint = projected(A, B, ())
    singles = prod(projected((i,), (k+i,), c) for i, c in enumerate(C))
    L = Fraction(full, n)**n  # exp(n log(1/pass_probability))
    assert 1 <= K[0] <= information(A, B, ()) <= joint <= L
    assert singles == joint*K[0] <= L**2
    return int(K[0] > 1), int(n < full)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so the assertions are checked.")
    report = dict(symbolic=cohen())
    tested = strict = 0
    for k in range(1, 7):
        law = range(1 << k)
        weights = [[1]*len(law), [int(i == 0) for i in law],
                   [int(i == len(law)-1) for i in law],
                   [int(i.bit_count() % 2 == 0) for i in law]]
        weights.extend([((i*j + i*i + j) % 5) for i in law] for j in range(1, 5))
        for w in weights:
            strict += sampling(k, w)
            tested += 1
    assert strict
    report["sampling"] = dict(max_k=6, laws=tested, strict_fault_bounds=strict,
                              exact_concavity_checks=2*tested,
                              mask_pairs=sum(8*4**k for k in range(1, 7)))
    costs = [check_cost(k, m, s)
             for k, m, s in product((2, 3), (2, 3, 4, 5), range(6))]
    nonzero, filtered = map(sum, zip(*costs))
    assert nonzero and filtered
    report["conditional_KL"] = dict(laws=len(costs), nonzero_root_defects=nonzero,
                                    conditioning_changes_law=filtered,
                                    arithmetic="exact rational exponentials of scaled entropies")
    report["scope"] = ("Symbolic complement certificate plus finite sampling and KL "
                       "checks. No machine verification of the full theorem.")
    report["passed"] = True
    output = json.dumps(report, sort_keys=True, indent=2)
    if "--write" in sys.argv:
        Path(__file__).with_suffix(".json").write_text(output+"\n", encoding="utf-8")
    print(output)


if __name__ == "__main__":
    main()

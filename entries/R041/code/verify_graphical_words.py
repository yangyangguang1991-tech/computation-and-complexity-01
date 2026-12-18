"""Exhaustive independent small-alphabet checks for the stationary coverage criterion."""
from itertools import combinations, permutations, product
import json

from graphical_design import digit_layout, letter, matching_example


def mask(symbols):
    return sum(1 << i for i in symbols)


def compatible_masks(n, k):
    values = [mask(s) for s in combinations(range(n), k)]
    out = {}
    full = (1 << n) - 1
    assert k * k % n == 0
    for a in values:
        for b in values:
            shifted = b
            ok = True
            for _ in range(n):
                if (a & shifted).bit_count() != k * k // n:
                    ok = False
                    break
                shifted = ((shifted << 1) & full) | (shifted >> (n - 1))
            out[a, b] = ok
    return values, out


def ternary_words():
    values, compat = compatible_masks(9, 3)
    full = (1 << 9) - 1
    words = [(a, b, full ^ a ^ b) for a in values for b in values if not a & b]
    assert len(words) == 1680
    good = set()
    for i, a in enumerate(words):
        for b in words[i+1:]:
            if all(compat[x, y] for x in a for y in b):
                good.add(frozenset((a, b)))

    def encode(w):
        return tuple(mask(i for i, x in enumerate(w) if x == v) for v in range(3))

    low = {encode(p * 3) for p in permutations(range(3))}
    high = {encode([col[i] for i in range(3) for col in columns])
            for columns in product(permutations(range(3)), repeat=3)}
    predicted = {frozenset((a, b)) for a in low for b in high}
    assert good == predicted and len(good) == 1296
    return {"words": len(words), "unordered_passing_pairs": len(good),
            "first_band": len(low), "second_band": len(high)}


def binary_words():
    masks, compat = compatible_masks(8, 4)
    words = {a: tuple(a >> i & 1 for i in range(8)) for a in masks}
    good = set()
    for a, b, c in combinations(masks, 3):
        if not (compat[a, b] and compat[a, c] and compat[b, c]):
            continue
        wa, wb, wc = words[a], words[b], words[c]
        if all(len({(wa[t], wb[(t+d) % 8], wc[(t+e) % 8])
                    for t in range(8)}) == 8 for d in range(8) for e in range(8)):
            good.add(frozenset((a, b, c)))
    bands = []
    for length in [2, 4, 8]:
        half = length // 2
        words_in_band = set()
        for first in product(range(2), repeat=half):
            period = first + tuple(1-x for x in first)
            word = period * (8 // length)
            words_in_band.add(mask(i for i, x in enumerate(word) if x))
        bands.append(words_in_band)
    assert good == {frozenset(s) for s in product(*bands)} and len(good) == 128
    return {"words": len(masks), "band_sizes": list(map(len, bands)), "winning_triples": len(good)}


def composite_examples():
    design, edges = matching_example()
    n = design["period"]
    words = [[letter(design, v, t) for t in range(2*n)] for v in range(design["vertices"])]
    count = 0
    for a, b, c in edges:
        wa, wb, wc = words[a], words[b], words[c]
        for db in range(n):
            for dc in range(n):
                tuples = {16*wa[t]+4*wb[t+db]+wc[t+dc] for t in range(n)}
                assert len(tuples) == n
                count += 1
    points = list(combinations(range(6), 2))
    independent_five = [set(s) for s in combinations(range(15), 5)
                        if all(set(points[i]) & set(points[j]) for i, j in combinations(s, 2))]
    assert len(independent_five) == 6
    assert all(a & b for a, b in combinations(independent_five, 2))
    assert not any(all(set(points[i]) & set(points[j]) for i,j in combinations(s, 2))
                   for s in combinations(range(15), 6))
    assert all(min(3, min(points[i])) != min(3, min(points[j]))
               for i,j in combinations(range(15), 2) if set(points[i]).isdisjoint(points[j]))
    mixed = digit_layout(6, 2, 2, [[0, 1]], {"2": [[0], [1]], "3": [[1], [0]]})
    assert all(len({(letter(mixed, 0, t), letter(mixed, 1, t, d)) for t in range(36)}) == 36
               for d in range(36))
    return {"q4_r3_shadow_chromatic_number": 4, "hyperedges": len(edges), "period": n,
            "verified_relative_phases_over_all_edges": count, "q6_r2_verified_relative_phases": 36}


if __name__ == "__main__":
    print(json.dumps({"ternary_r2": ternary_words(), "binary_r3": binary_words(),
                      "composite": composite_examples()}, sort_keys=True, indent=2))


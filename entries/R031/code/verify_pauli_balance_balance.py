"""Exact finite checks for balanced Pauli schedules. Python 3.10+, standard library."""
import json
from collections import Counter


def span(basis):
    elements = [0]
    for pivot in basis:
        elements += [value ^ pivot for value in elements]
    return elements


def trace_product(left, right):
    # Bits (a,b) encode a+b*w, with w^2=w+1. Tr(a+b*w)=b.
    a, b = left & 1, left >> 1
    c, d = right & 1, right >> 1
    return (a*d ^ b*c ^ b*d) & 1


def bilinear(rank):
    size = 1 << (2*rank)
    if rank == 4:
        entries = [tuple((v >> (2*j)) & 3 for j in range(4)) for v in range(size)]
        def form(x, y):
            a, b, c, d = entries[x]
            e, f, g, h = entries[y]
            return trace_product(a, g) ^ trace_product(c, e) ^ trace_product(b, h) ^ trace_product(d, f)
    else:
        mask = (1 << rank) - 1
        def form(x, y):
            return ((((x & mask) & (y >> rank)) ^ ((y & mask) & (x >> rank))).bit_count() & 1)
    return [[form(x, y) for y in range(size)] for x in range(size)]


def geometry(rank):
    size = 1 << (2*rank)
    form = bilinear(rank)
    bases = [()]
    for dimension in range(rank):
        children = []
        for base in bases:
            elements = span(base)
            low = 1 << max(elements).bit_length() if base else 1
            for new in range(low, size):
                if any(form[new][old] for old in base):
                    continue
                if any((new ^ old) < new for old in elements):
                    continue
                children.append(base + (new,))
        bases = children
    generators = [span(base) for base in bases]
    incident = {}
    for i, elements in enumerate(generators):
        for f in range(1, 1 << rank):
            face = tuple(sorted(v for j, v in enumerate(elements) if (f & j).bit_count() % 2 == 0))
            incident.setdefault(face, []).append(i)
    assert all(len(row) == 3 for row in incident.values())
    return generators, list(incident.values())


def even_kernel(rows, count):
    equations = [sum(1 << i for i in row) for row in rows]
    pivots, free = [], []
    for j in range(count):
        r = len(pivots)
        k = next((h for h in range(r, len(equations)) if equations[h] >> j & 1), None)
        if k is None:
            free.append(j)
            continue
        equations[r], equations[k] = equations[k], equations[r]
        for h in range(len(equations)):
            if h != r and equations[h] >> j & 1:
                equations[h] ^= equations[r]
        pivots.append(j)
    return [(1 << j) | sum(1 << col for i, col in enumerate(pivots) if equations[i] >> j & 1) for j in free]


def exact_twos(planes, rows):
    # Odd-position supports have even intersection with each three-element row.
    count = len(planes)
    basis = even_kernel(rows, count)
    universe = (1 << count) - 1
    line_masks = [sum(1 << i for i in row) for row in rows]
    all_lines = (1 << len(rows)) - 1
    through = [sum(1 << j for j, mask in enumerate(line_masks) if mask >> i & 1) for i in range(count)]
    histogram, centers = Counter(), Counter()
    cases = 0

    def fill(available, doubles, single):
        if not available:
            weights = [2 if doubles >> i & 1 else (single >> i) & 1 for i in range(count)]
            assert all(sum(weights[i] for i in row) == 2 for row in rows)
            selected = [set(planes[i]) - {0} for i, w in enumerate(weights) if w == 2]
            common = set.intersection(*selected) if selected else set()
            histogram[(len(selected), weights.count(1), len(common))] += 1
            if len(common) == 1:
                centers[next(iter(common))] += 1
            return
        options = None
        for j, row in enumerate(rows):
            if not available >> j & 1:
                continue
            legal = [i for i in row if through[i] & available == through[i]]
            if not legal:
                return
            if options is None or len(legal) < len(options):
                options = legal
        for i in options:
            fill(available ^ through[i], doubles | (1 << i), single)

    single = 0
    for counter in range(1 << len(basis)):
        if counter:
            single ^= basis[(counter & -counter).bit_length()-1]
        allowed = universe ^ single
        uncovered = all_lines
        for j, row in enumerate(line_masks):
            on = row & single
            if on:
                assert on.bit_count() == 2
                allowed &= ~(row ^ on)
                uncovered ^= 1 << j
        if any((row & allowed) == 0 for j, row in enumerate(line_masks) if uncovered >> j & 1):
            continue
        cases += 1
        fill(uncovered, 0, single)
    return {
        "binary_nullity": len(basis), "parity_supports": 1 << len(basis), "supports_after_pruning": cases,
        "type_counts": {",".join(map(str, key)): value for key, value in histogram.items()},
        "centers": len(centers), "schedules_per_center": sorted(set(centers.values())),
    }


def multiply_omega(value):
    result = 0
    for j in range(4):
        digit = (value >> (2*j)) & 3
        result |= (0, 2, 3, 1)[digit] << (2*j)
    return result


def four_qubits():
    generators, faces = geometry(4)
    mult = []
    for generator in generators:
        subset = set(generator)
        size = sum(multiply_omega(v) in subset for v in subset)
        mult.append({1: 1, 4: 0, 16: 2}[size])
    face_pattern = Counter(tuple(sorted(mult[i] for i in row)) for row in faces)
    assert all(sum(pattern) == 2 for pattern in face_pattern)
    return {"generators": len(generators), "ridges": len(faces), "weight_counts": dict(Counter(mult)),
            "line_patterns": {",".join(map(str, k)): v for k, v in face_pattern.items()}, "uses": sum(mult)}


def main():
    planes, lines = geometry(3)
    small = exact_twos(planes, lines)
    assert small["type_counts"] == {"5,80,1": 378} and small["schedules_per_center"] == [6]
    result = {"three_qubits": {"generators": len(planes), "ridges": len(lines), **small}, "four_qubits": four_qubits()}
    assert result["four_qubits"]["uses"] == 1530
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

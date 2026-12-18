"""Shortest-window stationary clocks for local measurements. Only the Python standard library."""
from argparse import ArgumentParser
from collections import deque
from itertools import product
from pathlib import Path
import json


TERNARY_FOUR = "000010012022110212221201012111122101101022001110020200222201220210201120002112121"


def inverse(permutation):
    result = [0] * len(permutation)
    for x, y in enumerate(permutation):
        result[y] = x
    return result


def latin_word(rows):
    q = len(rows)
    current = 0
    word = []
    for _ in range(q):
        for row in rows:
            word.append(current)
            current = row[current]
    if current != 0 or len(set(word[::q])) != q:
        raise ValueError("the ordered product must be one cycle")
    return word


def odd_rows(q):
    h = (q - 1) // 2
    offsets = [j for i in range(1, h+1) for j in (q-(2*i-1), 2*i-1)]
    # In residue class 5 mod 6 the extra step falls within the second opposite pair.
    offsets.insert(3 if h % 3 == 2 else 2, 0)
    twist = [1, 2, 0, *range(3, q)]
    return [[(v + j) % q for v in twist] for j in offsets]


def augment_matching(outgoing):
    q = len(outgoing)
    right_to_left = [-1] * q
    for root in range(q):
        queue = deque([root])
        predecessor = {}
        seen_left = {root}
        free = None
        while queue and free is None:
            u = queue.popleft()
            for v in sorted(outgoing[u]):
                if v in predecessor:
                    continue
                predecessor[v] = u
                mate = right_to_left[v]
                if mate == -1:
                    free = v
                    break
                if mate not in seen_left:
                    seen_left.add(mate)
                    queue.append(mate)
        if free is None:
            raise ValueError("regular bipartite factor missing")
        previous = {u: v for v, u in enumerate(right_to_left) if u >= 0}
        while True:
            u = predecessor[free]
            right_to_left[free] = u
            if u == root:
                break
            free = previous[u]
    return inverse(right_to_left)


def even_rows(q):
    """Factor the residual simple regular graph after constructing the first four rows."""
    h = (q - 4) // 2
    length = 2*h + 1
    identity = list(range(q))
    first = [identity.copy() for _ in range(3)]
    extra = list(range(length, q))
    for i, vertex in enumerate(extra):
        first[1][vertex] = extra[(i+1) % 3]
        first[2][vertex] = extra[(i+2) % 3]

    def pair(permutation, a, b):
        permutation[a], permutation[b] = b, a

    for i in range(2*h):
        pair(first[i % 2], i, i+1)
    pair(first[2], 2*h, 0)
    perm = [first[2][first[1][first[0][x]]] for x in identity]

    def other_elements(v):
        ring = []
        x = perm[v]
        while x != v:
            ring.append(x)
            x = perm[x]
        return ring

    matching = identity.copy()
    pair(matching, 2, 2*h)
    left = deque(other_elements(2))
    right = deque(other_elements(2*h))
    allot = (h-1) % 4
    for i, v in enumerate(extra):
        side = left if i < allot else right
        pair(matching, v, side.popleft())
    for side in (left, right):
        while side:
            a, b, c, d = (side.popleft() for _ in range(4))
            pair(matching, a, c)
            pair(matching, b, d)
    rows = [*first, matching]
    rest = [set(identity) - {row[u] for row in rows} for u in identity]
    directed = [set() for _ in identity]
    for v in identity:
        stack = [v]
        while stack:
            u = stack[-1]
            if not rest[u]:
                stack.pop()
                continue
            w = min(rest[u])
            rest[u].remove(w)
            rest[w].remove(u)
            directed[u].add(w)
            stack.append(w)
    for _ in range((q-4)//2):
        pi = augment_matching(directed)
        rows.extend((pi, inverse(pi)))
        for u, v in enumerate(pi):
            directed[u].remove(v)
    return rows


def pair_word(q):
    if type(q) is not int or q < 2:
        raise ValueError("q must be an integer at least two")
    if q == 2:
        return [0, 0, 1, 1]
    if q in (3, 4):
        # An increment word with pairwise distinct adjacent windows and a unit sum.
        inc = [1, 1, 2] if q == 3 else [1, 2, 3, 3]
        return integrate(q, inc)
    if q % 2:
        return latin_word(odd_rows(q))
    if q == 6:
        twist = [1, 2, 0, 3, 4, 5]
        return latin_word([[(x+j) % q for x in twist] for j in range(q)])
    if q % 4 == 0:
        return latin_word(even_rows(q))
    u = q // 2
    odd = pair_word(u)
    two = pair_word(2)
    return [u*two[t % 4]+odd[t % (u*u)] for t in range(q*q)]


def integrate(q, increments):
    x = 0
    word = []
    for _ in range(q):
        for z in increments:
            word.append(x)
            x = (x+z) % q
    return word


def primitive_coefficients(p, s):
    """Search a companion recurrence having one orbit on all nonzero states."""
    start = (0,) * (s-1) + (1,)
    for coeff in product(range(p), repeat=s):
        if coeff[0] == 0:
            continue
        state = start
        for length in range(1, p**s):
            value = sum(a*b for a,b in zip(coeff, state)) % p
            state = (*state[1:], value)
            if state == start:
                if length == p**s-1:
                    return list(coeff)
                break
    raise ValueError("primitive recurrence unavailable")


def prime_check(p):
    if type(p) is not int or p < 2:
        return False
    d = 2
    while d*d <= p:
        if p % d == 0:
            return False
        d += 1
    return True


def prime_level(p, depth):
    if not prime_check(p) or type(depth) is not int or depth < 1:
        raise ValueError("use a prime alphabet and positive depth")
    if depth == 1:
        return list(range(p)), None
    if p == 2 and depth == 2:
        return [0, 0, 1, 1], None
    s = depth - 1
    coeff = primitive_coefficients(p, s)
    start = (0,) * (s-1) + (1,)
    state = start
    increments = []
    while True:
        increments.append(state[0])
        if all(v == 1 for v in state):
            increments.append(1)
        nxt = sum(a*b for a,b in zip(coeff, state)) % p
        state = (*state[1:], nxt)
        if state == start:
            break
    if len(increments) != p**s or sum(increments) % p != 1:
        raise ValueError("invalid lifted period")
    return integrate(p, increments), coeff


def minimum_span(word):
    """First window length at which every position of this primitive word is unique."""
    n = len(word)
    doubled = tuple(word) * 2
    for size in range(1, n+1):
        if len({doubled[i:i+size] for i in range(n)}) == n:
            return size
    raise ValueError("word is not primitive")


def level_clock(p, depth):
    if depth == 2:
        return pair_word(p)
    if p == 3 and depth == 4:
        return [int(x) for x in TERNARY_FOUR]
    return prime_level(p, depth)[0]


def layout(data):
    if not isinstance(data, dict):
        raise ValueError("expected a JSON object")
    q, r = data['q'], data['r']
    if type(q) is not int or type(r) is not int or q < 2 or r < 2:
        raise ValueError("q and r must be integers at least two")
    if r > 2 and not prime_check(q):
        raise ValueError("higher localities in this constructor require a prime alphabet")
    levels = data['levels']
    if not isinstance(levels, list) or any(type(d) is not int or not 1 <= d <= r for d in levels):
        raise ValueError("invalid levels")
    edges = data['edges']
    if not edges:
        raise ValueError("at least one hyperedge is required")
    for edge in edges:
        if (len(edge) != r or any(type(v) is not int or not 0 <= v < len(levels) for v in edge)
                or {levels[v] for v in edge} != set(range(1, r+1))):
            raise ValueError("each edge must contain every level once")
    programs = {d: (list(range(q)) if d == 1 else level_clock(q, d)) for d in sorted(set(levels))}
    result = {"q": q, "r": r, "rounds": q**r, "levels": levels,
              "words": programs, "observed_history_by_level": {d: minimum_span(w) for d,w in programs.items()},
              "initial_phases": "independently uniform modulo each word length"}
    if 'time' in data:
        phases = data['phases']
        if type(data['time']) is not int or len(phases) != len(levels) or any(type(x) is not int for x in phases):
            raise ValueError("provide a time and an integer phase for each site")
        result['output'] = [programs[d][(data['time']+a) % len(programs[d])] for a,d in zip(phases,levels)]
    return result


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("layout", nargs="?", type=Path)
    args = parser.parse_args()
    if args.layout:
        result = layout(json.loads(args.layout.read_text(encoding="utf-8-sig")))
    else:
        result = {str(q): {"slow_word": pair_word(q), "memory": minimum_span(pair_word(q))}
                  for q in [2,3,4,5,6,8]}
        result["ternary_four"] = layout({"q":3,"r":4,"levels":[1,2,3,4],"edges":[[0,1,2,3]]})
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()


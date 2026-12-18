"""Construct the sharp second-order or minimum-length digit schedules of graphical."""
import itertools
import json
import sys
from collections import deque
from pathlib import Path


# Circular words give the successor at each active two-letter history.
ORBITS = {
    "clock": ("120",),
    "six": ("011220",),
    "nine": ("011210220",),
    "split": ("0210", "11220"),
}


def kernel(name):
    moves = {}
    for orbit in ORBITS[name]:
        for i in range(len(orbit)):
            history = orbit[i - 1] + orbit[i]
            assert history not in moves
            moves[history] = int(orbit[(i + 1) % len(orbit)])
    histories = sorted(moves)
    letters = [state[-1] for state in histories]
    assert all(letters.count(str(j)) * 3 == len(histories) for j in range(3))
    return {"initial_equiprobable_histories": histories,
            "successor_by_history": dict(sorted(moves.items()))}


def three_colours(adjacency):
    """Exact DSATUR backtracking, using an explicit stack."""
    size = len(adjacency)
    pending = [[-1] * size]
    while pending:
        colours = pending.pop()
        remaining = [i for i, colour in enumerate(colours) if colour == -1]
        if not remaining:
            return colours
        used = {i: {colours[j] for j in adjacency[i] if colours[j] >= 0}
                for i in remaining}
        v = max(remaining, key=lambda i: (len(used[i]), len(adjacency[i]), -i))
        limit = min(2, max(colours, default=-1) + 1)
        for c in reversed(range(limit + 1)):
            if c not in used[v]:
                trial = colours.copy()
                trial[v] = c
                pending.append(trial)
    return None


def graph_design(n, edges, supplied=None):
    if type(n) is not int or n < 0:
        raise ValueError("n must be a nonnegative integer")
    adj = [set() for _ in range(n)]
    for u, v in edges:
        if any(type(i) is not int or not 0 <= i < n for i in (u, v)) or u == v:
            raise ValueError("invalid simple graph edge")
        adj[u].add(v)
        adj[v].add(u)
    if supplied is not None:
        if (len(supplied) != n or any(type(c) is not int or not 0 <= c < 3 for c in supplied)
                or any(supplied[i] == supplied[j] for i in range(n) for j in adj[i])):
            raise ValueError("supplied colours must be a proper colouring with 0, 1, 2")
    colours = [-1] * n
    bipartite = True
    for start in range(n):
        if colours[start] >= 0:
            continue
        colours[start] = 0
        queue = deque([start])
        while queue:
            u = queue.popleft()
            for v in adj[u]:
                if colours[v] == -1:
                    colours[v] = 1 - colours[u]
                    queue.append(v)
                elif colours[u] == colours[v]:
                    bipartite = False
    if bipartite:
        rules = ["clock", "split"]
        deadline = 15 if any(adj) else 0
    else:
        colours = supplied if supplied is not None else three_colours(adj)
        if colours is None:
            return {"finite": False, "deadline": None}
        rules = ["six", "nine", "split"]
        deadline = 30
    assignment = [rules[c] if adj[i] else "clock" for i, c in enumerate(colours)]
    return {"finite": True, "deadline": deadline, "vertices": assignment,
            "rules": {s: kernel(s) for s in sorted(set(assignment))}}


def factor(q):
    if type(q) is not int or q < 2:
        raise ValueError("q must be an integer at least two")
    factors = {}
    p = 2
    while p * p <= q:
        while q % p == 0:
            q //= p
            factors[p] = factors.get(p, 0) + 1
        p += 1
    if q > 1:
        factors[q] = 1
    return factors


def digit_layout(q, r, n, edges, levels):
    if type(r) is not int or r < 2 or type(n) is not int or n < r:
        raise ValueError("need n >= r >= 2")
    factors = factor(q)
    if set(levels) != {str(p) for p in factors}:
        raise ValueError("one level assignment is required for every prime")
    if not edges:
        raise ValueError("at least one target hyperedge is required")
    for edge in edges:
        if (len(edge) != r or len(set(edge)) != r or
                any(type(v) is not int or not 0 <= v < n for v in edge)):
            raise ValueError("invalid uniform hyperedge")
    for p, a in factors.items():
        positions = levels[str(p)]
        if len(positions) != n:
            raise ValueError("missing vertex assignments")
        for part in positions:
            if (len(part) != a or len(set(part)) != a or
                    any(type(i) is not int or not 0 <= i < r * a for i in part)):
                raise ValueError("invalid digit positions")
        if any(len({j for v in e for j in positions[v]}) != r * a for e in edges):
            raise ValueError("overlapping digit positions on a hyperedge")
    return {"q": q, "r": r, "period": q ** r, "vertices": n, "levels": levels,
            "phase_distribution": "independent uniform residues modulo period, one per site"}


def letter(layout, vertex, time, phase=0):
    result = 0
    for p_text, positions in sorted(layout["levels"].items(), key=lambda item: int(item[0])):
        p = int(p_text)
        part = positions[vertex]
        t = time + phase
        component = sum((t // p ** d % p) * p ** i for i, d in enumerate(part))
        result = result * p ** len(part) + component
    return result


def matching_example():
    vertices = list(itertools.combinations(range(6), 2))
    edges = [list(s) for s in itertools.combinations(range(len(vertices)), 3)
             if len({v for i in s for v in vertices[i]}) == 6]
    assert len(vertices) == len(edges) == 15
    return digit_layout(4, 3, len(vertices), edges, {"2": [list(v) for v in vertices]}), edges


def examples():
    path = graph_design(3, [(0, 1), (1, 2)])
    triangle = graph_design(3, [(0, 1), (1, 2), (2, 0)])
    complete = graph_design(4, itertools.combinations(range(4), 2))
    empty = graph_design(0, [])
    matching, edges = matching_example()
    assert [path["deadline"], triangle["deadline"], complete["deadline"], empty["deadline"]] == [15, 30, None, 0]
    return {"path": path, "triangle": triangle, "complete_four": complete, "empty": empty,
            "four_symbol_example": {"design": matching, "edges": edges}}


def main():
    if not sys.argv[1:]:
        obj = examples()
    else:
        data = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8-sig"))
        if data["mode"] == "two-step":
            obj = graph_design(data["n"], data["edges"], data.get("colours"))
        elif data["mode"] == "digits":
            obj = digit_layout(data["q"], data["r"], data["n"], data["edges"], data["levels"])
            if "time" in data:
                phases = data.get("phases", [0] * data["n"])
                if len(phases) != data["n"] or any(type(a) is not int for a in phases):
                    raise ValueError("one integer phase per vertex is required")
                obj["letters_at_time"] = [letter(obj, v, data["time"], phases[v]) for v in range(data["n"])]
        else:
            raise ValueError("mode must be two-step or digits")
    print(json.dumps(obj, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()


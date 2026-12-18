"""Construct minimum-memory tight clocks for prime setting alphabets (memory).

The two-body and small exceptional clocks are taken from the archived word.
For an odd composite alphabet this produces an order-d de Bruijn clock with
permutation columns wherever the theorem asserts one.  Memory is measured in
observed output symbols.  Python 3.10+ standard library.
"""
from argparse import ArgumentParser
from dataclasses import dataclass
import json

from word_clocks import TERNARY_FOUR, pair_word, prime_level


def encode(digits, q):
    value = 0
    for digit in digits:
        value = q*value + digit
    return value


@dataclass(frozen=True)
class Transfer:
    """A group of paths starting at the same difference history."""
    source: tuple
    target: tuple
    mapping: tuple


def euler(q, length, start, omitted, macros):
    size = q**length
    outgoing = [[] for _ in range(size)]
    for e in range(q*size):
        if e not in omitted:
            outgoing[e//q].append((e,e % size))
    for key,(source,target) in macros.items():
        outgoing[source].append((key,target))
    expected = sum(map(len,outgoing))
    vertices, incoming, backward = [start], [], []
    while vertices:
        node = vertices[-1]
        if outgoing[node]:
            key, target = outgoing[node].pop()
            vertices.append(target)
            incoming.append(key)
        else:
            vertices.pop()
            if incoming:
                backward.append(incoming.pop())
    if len(backward) != expected:
        raise ValueError("the residual graph is disconnected")
    walk = list(reversed(backward))
    node = start
    for edge in walk:
        u,v = (edge//q,edge%size) if edge >= 0 else macros[edge]
        if node != u:
            raise ValueError("discontinuous Euler tour")
        node = v
    if node != start:
        raise ValueError("open Euler tour")
    return walk


def path_edges(q, source, appended):
    vertex = encode(source,q)
    size = q**len(source)
    path = []
    for letter in appended:
        edge = vertex*q + letter
        path.append(edge)
        vertex = edge % size
    return path


def templates(q, length):
    if length == 2 and q >= 5:
        names, connector = ("01","02","03","04"), "01"
    elif length == 3:
        names, connector = ("001","002","021","102"), "001"
    elif length >= 4:
        seed = ("0010","0110","0111","1001")
        names = tuple(s.ljust(length,"0") if i%2 else s.rjust(length,"0") for i,s in enumerate(seed))
        connector = "00010" if length == 4 else "010"
    else:
        raise ValueError("these dimensions require a base construction")
    return tuple(tuple(map(int,s)) for s in names), tuple(map(int,connector))


def reflection_plan(q, depth):
    length = depth-2
    (a,b,c,d), connector = templates(q,length)
    ends = ((a,b),(c,d))
    removed = set()
    arcs = {}
    groups = {}
    for family,(u,v) in enumerate(ends):
        for index in range(q):
            path = path_edges(q,u,(index,*v))
            if len(set(path)) != len(path) or removed.intersection(path):
                raise ValueError("overlapping path templates")
            removed.update(path)
            key = -1-family*q-index
            arcs[key] = (encode(u,q),encode(v,q))
            groups[key] = family
    back = path_edges(q,b,connector)
    size = q**length
    if (len(set(back)) != len(back) or removed.intersection(back)
            or back[-1]%size != encode(a,q)):
        raise ValueError("invalid ordinary return path")
    reserved = -1
    del arcs[reserved]
    remainder = euler(q,length,encode(a,q),removed.union(back),arcs)
    route = [reserved,*back,*remainder]

    # On the first pass give all first-family reflections constant zero.
    # A reflection's constant has sign (-1)^(number of later reflections).
    phase = 0
    next_second = 0
    positive, negative = [], []
    constants = {}
    number = 0
    for edge in route:
        if edge >= 0:
            phase = (phase + edge//size)%q
            continue
        if groups[edge] == 1:
            constants[edge] = next_second
            next_second += 1
        else:
            (positive if number%2 else negative).append(edge)
        phase = (-phase + constants.get(edge,0))%q
        number += 1
    count = len(positive)
    if number != 2*q or next_second != q or not 0 < count < q:
        raise ValueError("both coefficient signs are required")
    total = q*(q-1)//2
    least = count*(count-1)//2
    target = ((1-phase+total)*pow(2,-1,q))%q
    extra = (target-least)%q
    selected = list(range(count))
    for j in range(count-1,-1,-1):
        increase = min(extra,q-count)
        selected[j] += increase
        extra -= increase
    if extra != 0:
        raise ValueError("subset-sum allocation failed")
    constants.update(zip(positive,selected))
    chosen = set(selected)
    constants.update(zip(negative,(i for i in range(q) if i not in chosen)))
    prepared = {}
    for key,family in groups.items():
        u,v = ends[family]
        prepared[key] = Transfer(u,v,tuple((constants[key]-x)%q for x in range(q)))
    return route, prepared


def adjacent_rows(q):
    rows = [list(range(q)) for _ in range(3)]
    for x in range(q):
        y = (x+1)%q
        row = 2 if x == q-1 else x%2
        rows[row][x], rows[row][y] = y,x
    return rows


def star_plan(q):
    # For q >= 7, remove three bidirected edges at each of the two centres.
    centres = (1,2)
    removed = set()
    for u in centres:
        for offset in (-1,0,1):
            a = (offset-u)%q
            removed.update((q*u+a,q*a+u))
    if len(removed) != 12:
        raise ValueError("the two stars must be disjoint")
    ordinary = euler(q,1,1,removed,{})
    split = next(i for i,e in enumerate(ordinary) if e//q == 2)
    displacement = sum(e//q for e in ordinary[:split])%q
    route = [-1,-2,-3,*ordinary[:split],-4,-5,-6,*ordinary[split:]]
    prepared = {}
    rows = adjacent_rows(q)
    for i,u in enumerate(centres):
        t = 0 if i == 0 else displacement+2
        for j,row in enumerate(rows):
            shift = tuple((t+row[(x-t)%q])%q for x in range(q))
            prepared[-1-3*i-j] = Transfer((u,),(u,),shift)
    return route, prepared


def expand(q, depth, route, transfers):
    divisor = q**(depth-2)
    columns = sum(1 if e >= 0 else len(transfers[e].source)+1 for e in route)
    if columns != q**(depth-1):
        raise ValueError("incorrect length of the bundled tour")
    word = []
    starts = set()
    x = 0
    for _ in range(q):
        if x in starts:
            raise ValueError("the row return map is not one cycle")
        starts.add(x)
        for edge in route:
            if edge >= 0:
                word.append(x)
                x = (x+edge//divisor)%q
            else:
                transfer = transfers[edge]
                value = x
                word.append(value)
                for digit in transfer.source:
                    value = (value+digit)%q
                    word.append(value)
                x = transfer.mapping[x]
    if x != 0:
        raise ValueError("the setting sequence does not close")
    return word


def five_cubed():
    rows = [0,1,3,4,2]
    control = tuple(map(int,"0010203041121314223243344"))
    x = 0
    word = []
    for _ in range(5):
        for entry in control:
            word.append(x)
            x = (rows[x]+entry)%5
    return word


def minimum_memory(q, depth):
    if type(q) is not int or type(depth) is not int or q < 2 or depth < 1:
        raise ValueError("q must be at least 2, and depth positive")
    if depth == 1:
        return 1
    if depth == 2:
        return 3 if q in (3,4) else 2
    if q == 2 or (q == 3 and depth == 3):
        return depth+1
    if q%2 == 1:
        return depth
    raise ValueError("higher depths of even composite alphabets are outside this classification")


def clock(q, depth):
    cost = minimum_memory(q,depth)
    if depth == 1:
        return list(range(q))
    if depth == 2:
        return pair_word(q)
    if cost > depth:
        return prime_level(q,depth)[0]
    if q == 3 and depth == 4:
        return list(map(int,TERNARY_FOUR))
    if (q,depth) == (5,3):
        return five_cubed()
    if depth == 3:
        return expand(q,depth,*star_plan(q))
    return expand(q,depth,*reflection_plan(q,depth))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("q",type=int,nargs="?")
    parser.add_argument("depth",type=int,nargs="?")
    args = parser.parse_args()
    if (args.q is None) != (args.depth is None):
        parser.error("supply both q and depth")
    if args.q is not None:
        result = {"q":args.q,"depth":args.depth,"memory":minimum_memory(args.q,args.depth),
                  "word":clock(args.q,args.depth)}
    else:
        cases = [(2,3),(3,1),(3,2),(3,3),(3,4),(3,5),(3,6),(5,3),(5,4),(7,3),(9,3)]
        result = {f"{q}^{d}":{"q":q,"depth":d,"memory":minimum_memory(q,d),"word":clock(q,d)}
                  for q,d in cases}
    print(json.dumps(result,sort_keys=True))


if __name__ == "__main__":
    main()

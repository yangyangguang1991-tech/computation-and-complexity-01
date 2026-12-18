"""Verify the constructed words, edge partitions, and feedback on the full tested orbits."""
from hashlib import sha256
import json

from memory_clocks import clock, minimum_memory, reflection_plan, star_plan


def profile(q, depth, word):
    size = q**depth
    stride = size//q
    memory = minimum_memory(q,depth)
    assert len(word) == size
    assert all(type(x) is int and 0 <= x < q for x in word)
    assert all(len(set(word[j::stride])) == q for j in range(stride))
    def count(length):
        prefix = 0
        for x in word[:length-1]:
            prefix = q*prefix+x
        limit = q**(length-1)
        seen = bytearray(q**length)
        for i in range(size):
            edge = q*prefix+word[(i+length-1)%size]
            seen[edge] = 1
            prefix = edge%limit
        return sum(seen)
    assert count(memory) == size
    if memory > 1:
        assert count(memory-1) < size
    return {"alphabet":q,"depth":depth,"period":size,"minimum_observed":memory,
            "word_sha256":sha256(bytes(word)).hexdigest()}


def direct_lifts(q, depth):
    # Rebuild the actual length-d histories at each step and each first symbol.
    # A global word count is checked above. Here no use is made of expand().
    length = depth-2
    turn, maps = star_plan(q) if depth == 3 else reflection_plan(q,depth)
    size = q**depth
    hits = bytearray(size)
    ordinary = transfers = 0

    def digits(v,k):
        out = [0]*k
        for i in range(k-1,-1,-1):
            v,out[i] = divmod(v,q)
        return tuple(out)

    def symbols(first, increments):
        row = [first]
        for a in increments:
            row.append((row[-1]+a)%q)
        return row

    def mark(win):
        code = 0
        for v in win:
            code = q*code+v
        assert not hits[code]
        hits[code] = 1

    for key in turn:
        if key >= 0:
            diffs = digits(key,length+1)
            for x in range(q):
                mark(symbols(x,diffs))
            ordinary += 1
        else:
            macro = maps[key]
            assert set(macro.mapping) == set(range(q))
            for x,y in enumerate(macro.mapping):
                path = symbols(x,macro.source)+symbols(y,macro.target)
                for j in range(length+1):
                    mark(path[j:j+depth])
            transfers += 1
    assert all(hits)
    return {"q":q,"depth":depth,"ordinary_steps":ordinary,"transfers":transfers,"histories":size}


def main():
    groups = ((2,range(1,8)),(3,range(1,13)),(5,range(1,8)),(7,range(2,7)),
              (9,range(2,6)),(11,range(2,6)),(15,(3,4)),(17,(3,4)),(25,(3,)))
    profiles = [profile(q,d,clock(q,d)) for q,depths in groups for d in depths]
    transfers = [direct_lifts(q,d) for q,d in ((3,5),(3,6),(3,7),(3,8),(5,4),(5,5),
                                                 (7,3),(9,3),(9,4),(15,3),(17,3))]
    assert len({(x['alphabet'],x['depth']) for x in profiles}) == len(profiles)
    print(json.dumps({"tested_words":profiles,"total_symbols":sum(s['period'] for s in profiles),
                      "individually_lifted_histories":transfers},sort_keys=True,indent=2))


if __name__ == '__main__':
    main()

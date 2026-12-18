from itertools import combinations
from fractions import Fraction
from math import comb
from pathlib import Path
import json, hashlib

if not __debug__:
    raise SystemExit('Run with assertions enabled.')

def error(m,columns,p):
    ok=Fraction()
    for s in range(1,1<<m):
        r=sum(1 for c in columns if (s&c) not in (0,s))
        ok+=(-1)**(s.bit_count()+1)*p**r
    return 1-ok/m
fair=[c for c in range(128) if c.bit_count()==3]
star=[c for c in fair if c&1]*2+[7,13,25,49,35]
assert len(fair)==len(star)==35
def pairs(tab):
    return sum(4-len({((c>>j)&1,(d>>j)&1) for j in range(7)}) for c,d in combinations(tab,2))
assert [pairs(t) for t in (fair,star)]==[70,50]
gap=error(7,fair,Fraction(29,30))-error(7,star,Fraction(29,30))
assert gap>0

# A second method counts the partitions of the messages induced by the
# unerased coordinates. At probability 29/30 the integer weights of an
# erased and a retained coordinate are 29 and 1.
def partition_error(columns):
    from collections import defaultdict
    states = {(127,): 1}
    for col in columns:
        nxt = defaultdict(int)
        for blocks, weight in states.items():
            nxt[blocks] += 29 * weight
            cut = tuple(sorted(piece for part in blocks
                               for piece in (part & col, part & ~col) if piece))
            nxt[cut] += weight
        states = nxt
    den = 30**len(columns)
    assert sum(states.values()) == den
    return Fraction(sum((7-len(blocks))*w for blocks,w in states.items()), 7*den)

assert partition_error(fair) - partition_error(star) == gap

# In the five-message problem a column may be complemented to have
# support of size at most two. Test the full range of multisets through
# length six. The four residue classes and the n=2 exception all occur.
from itertools import combinations_with_replacement
types5 = [c for c in range(32) if 1 <= c.bit_count() <= 2]
loss = {(a,b):4-len({((a >> j)&1, (b >> j)&1) for j in range(5)})
        for a in types5 for b in types5}
for length in range(2,7):
    best = min(sum(loss[p] for p in combinations(tab,2))
               for tab in combinations_with_replacement(types5, length))
    assert best == max(0,(length*length+3)//4-length)

print(json.dumps({'all_triples_deficit':pairs(fair),'star_deficit':pairs(star),'exact_improvement':str(gap)},indent=2))

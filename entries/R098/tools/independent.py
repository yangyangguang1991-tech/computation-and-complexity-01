"""Punctures each length-eight witness and enumerates possible additions at distance at least three. It also tests every two-word deletion from the perfect code."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

H={0,15,51,60,85,90,102,105,150,153,165,170,195,204,240,255}
families=[(H-{0,15,51,195})|{3}, H-{0,15,51}, H-{0,255,15}]
def additions(C):
    return {x for x in range(128) if all((x^v).bit_count()>=3 for v in C)}
def puncture(C):
    return {v>>1 for v in C}
assert [len(additions(puncture(c))) for c in families]==[0,3,3]
P=puncture(H)
for a,b in combinations(P,2):
    assert additions(P-{a,b})=={a,b}

def binary():
    # Translate a codeword to zero. Restrict remaining points to admissible even vectors.
    vertices=[x for x in range(1,256) if x.bit_count() in (4,6,8)]
    neighbours={x:sum(1<<y for y in vertices if (x^y).bit_count()>=4) for x in vertices}
    def generate(mask,need,acc):
        if need==0:
            yield acc
            return
        while mask.bit_count()>=need:
            bit=mask&-mask
            v=bit.bit_length()-1
            mask^=bit
            yield from generate(mask&neighbours[v],need-1,acc+(v,))
    universe=sum(1<<x for x in vertices)
    # Puncture/extend by the parity bit to pass between distance three and four.
    for size in range(14,17):
        total=0
        for words in generate(universe,size-1,(0,)):
            candidates=universe
            for x in words[1:]:
                candidates&=neighbours[x]
            assert sum(1 for _ in generate(candidates,16-size,()))==1
            total+=1
        assert total=={14:3150,15:450,16:30}[size]
        print('R098  Size',size,'normalized codes',total,'all with a unique completion',flush=True)
binary()
print("R098 independent calculation passed.")

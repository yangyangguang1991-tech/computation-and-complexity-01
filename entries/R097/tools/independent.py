"""Counts all pair distances in each of the three length-eight witnesses and checks the integral barycenter."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

H={0,15,51,60,85,90,102,105,150,153,165,170,195,204,240,255}
families=[(H-{0,15,51,195})|{3}, H-{0,15,51}, H-{0,255,15}]
def signature(C):
    d=Counter((a^b).bit_count() for a,b in combinations(C,2))
    assert set(d)<={4,6,8} and sum(d.values())==78
    return tuple(d[k] for k in (4,6,8))
A,B,C=map(signature,families)
assert (A,B,C)==((70,4,4),(73,0,5),(72,0,6))
assert [(a+2*b+c)/4 for a,b,c in zip(A,B,C)]==[72,1,5]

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
    profile=Counter()
    for words in generate(universe,12,(0,)):
        c=Counter((x^y).bit_count() for x,y in combinations(words,2))
        profile[c[4],c[6],c[8]]+=1
    assert profile[(70,4,4)]==2730 and profile[(72,0,6)]==2730 and profile[(73,0,5)]==10920
    assert set(profile)=={(70,4,4),(73,0,5),(72,0,6)}
    print('R097  Length eight, size thirteen, containing zero',sorted(profile.items()),flush=True)
binary()
print("R097 independent calculation passed.")

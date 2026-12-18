"""Enumerates binary isotropic spaces through three qubits and counts all maximal extensions of every hyperplane."""
from fractions import Fraction as F
from itertools import combinations, product, permutations, combinations_with_replacement
from math import comb, factorial, isqrt, prod, log, exp, ceil, floor, sqrt
from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("Run this calculation with assertions enabled.")

def anti(a, b):
    return sum(bool(x and y and x != y) for x, y in zip(a, b)) % 2

def xor(a, b):
    return tuple(x ^ y for x, y in zip(a, b))

def rotate(p, a):
    return xor(p, a) if anti(p, a) else p

def value(p):
    return 3 ** p.count(0)

for n in (1,2,3):
    allp=list(product(range(4),repeat=n))
    level={frozenset([allp[0]])}
    for k in range(n):
        incidence=Counter()
        upper=set()
        for U in level:
            extensions=set()
            for p in allp:
                if p in U or any(anti(p,x) for x in U):
                    continue
                extensions.add(U|frozenset(xor(p,x) for x in U))
            for V in extensions:
                incidence[V]+=1
            upper.update(extensions)
            if k==n-1:
                assert len(extensions)==3
        level=upper
    assert len(level)==prod(2**i+1 for i in range(1,n+1))
    assert set(incidence.values())=={2**n-1}
assert 850+1360+85==2295 and 1360+2*85==2*2295//3

def commuting():
    # Reconstruct incidences from bit words, independently of the stored lists.
    def orth(a,b):
        return (((a>>3)&b&7).bit_count()+((b>>3)&a&7).bit_count())%2==0
    lines={tuple(sorted((a,b,a^b))) for a,b in combinations(range(1,64),2) if orth(a,b)}
    bases=sorted({tuple(sorted([*L,v,*(v^x for x in L)])) for L in lines
                  for v in range(1,64) if v not in L and all(orth(v,x) for x in L)})
    assert (len(lines),len(bases))==(315,135)
    rows=[tuple(i for i,B in enumerate(bases) if all(x in B for x in L)) for L in sorted(lines)]
    through=[[] for _ in bases]
    for row in rows:
        assert len(row)==3
        for v in row:
            through[v].append(row)
    assert all(len(z)==7 for z in through)
    def classify(target):
        # Every unknown is a nonnegative integer at most the required line sum.
        def branch(assign,pending):
            while pending:
                v,value=pending.pop()
                if assign[v]>=0:
                    if assign[v]!=value:return 0
                    continue
                assign[v]=value
                for row in through[v]:
                    rest=target
                    free=[]
                    for u in row:
                        if assign[u]<0:free.append(u)
                        else:rest-=assign[u]
                    if rest<0 or rest>target*len(free):return 0
                    if len(free)==1:pending.append((free[0],rest))
                    elif rest==0:pending.extend((u,0) for u in free)
            choice=-1
            best=-1
            bound=target
            for i,value in enumerate(assign):
                if value>=0:continue
                score=0
                upper=target
                for row in through[i]:
                    rest=target
                    for u in row:
                        if assign[u]>=0:
                            score+=1
                            rest-=assign[u]
                    upper=min(upper,rest)
                if score>best:choice=i;best=score;bound=upper
            if choice<0:
                assert all(sum(assign[v] for v in r)==target for r in rows)
                return 1
            return sum(branch(assign[:],[(choice,x)]) for x in range(bound+1))
        # Branch on all feasible values of a chosen triple. No quotient by symmetry.
        return sum(branch([-1]*135,list(zip(rows[0],values)))
                   for values in product(range(target+1),repeat=3) if sum(values)==target)
    assert classify(1)==0
    print('R031  Multiplicity one impossible on three qubits',flush=True)
    count=classify(2)
    assert count==378,count
    print('R031  Multiplicity two has',count,'labelled solutions',flush=True)
commuting()
print("R031 independent calculation passed.")

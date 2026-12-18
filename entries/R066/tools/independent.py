"""Enumerates all fifteen two-qubit stabilizer bases and computes the exact inverse coverage sum."""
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

points=list(product(range(4),repeat=2))[1:]
bases={frozenset([p,q,xor(p,q)]) for p,q in combinations(points,2) if not anti(p,q)}
assert len(bases)==15
counts=Counter(p for b in bases for p in b)
assert set(counts)==set(points) and set(counts.values())=={3}
assert 1+sum(F(15,c) for c in counts.values())==76
for n in range(2,7):
    for m in range(n//2+1):
        a=[[1]+[5]*15]*m+[[1]+[3]*3]*(n-2*m)
        assert sum(prod(r) for r in product(*a))==76**m*10**(n-2*m)
print("R066 independent calculation passed.")

def audit_chord_diagrams():
    """Reconstruct the pivot computation without using the design tables."""
    from itertools import combinations, product
    from collections import Counter
    def match(points):
        if not points:
            yield ()
            return
        for j in range(1,len(points)):
            for rest in match(points[1:j]+points[j+1:]):
                yield ((points[0],points[j]),)+rest
    def adjacency(word):
        labels=sorted(set(word))
        M={x:0 for x in labels}
        for i,x in enumerate(labels):
            a,b=word.index(x),len(word)-1-word[::-1].index(x)
            for y in labels[i+1:]:
                if word[a+1:b].count(y)==1:
                    M[x]|=1<<y
                    M[y]|=1<<x
        return M
    def rank(M):
        basis={}
        for x in M.values():
            while x:
                j=x.bit_length()
                if j in basis:
                    x^=basis[j]
                else:
                    basis[j]=x
                    break
        return len(basis)
    total=pivots=averages=0
    groups=Counter()
    for k in range(1,7):
        for pairs in match(tuple(range(2*k))):
            total+=1
            w=[0]*(2*k)
            for j,(a,b) in enumerate(pairs):
                w[a]=w[b]=j
            M=adjacency(w)
            r=rank(M)
            groups[k,r]+=1
            edges=[(i,j) for i,j in combinations(range(k),2) if (M[i]>>j)&1]
            for i,j in edges:
                a,c=pairs[i]
                b,d=pairs[j]
                assert a<b<c<d
                parts=(w[a+1:b],w[b+1:c],w[c+1:d],w[d+1:]+w[:a])
                short=parts[2]+parts[1]+parts[0]+parts[3]
                N=adjacency(short)
                assert rank(N)==r-2
                for x in N:
                    row=M[x]
                    if (row>>i)&1: row^=M[j]
                    if (M[x]>>j)&1: row^=M[i]
                    assert row==N[x]
                p,q,u=map(len,parts[:3])
                word=[i]+short[u+q:u+q+p]+[j]+short[u:u+q]+[i]+short[:u]+[j]+short[u+q+p:]
                assert word==w[a:]+w[:a]
                pivots+=1
            if k<=4:
                for t in (1,2,3):
                    # A nonidentity axis has weight t; two distinct such axes anticommute.
                    direct=0
                    for labels in product(range(4),repeat=k):
                        neg=sum(bool(labels[i] and labels[j] and labels[i]!=labels[j]) for i,j in edges)
                        direct+=(-1)**neg*t**sum(x!=0 for x in labels)
                    # Sum over binary X and Z labels independently, using their symplectic sign.
                    binary=0
                    for x in range(1<<k):
                        term=1
                        for i in range(k):
                            bit=(x>>i)&1
                            odd=(x&M[i]).bit_count()&1
                            term*= (t if bit else 1) + (-t if odd else t)
                        binary+=term
                    assert direct==binary
                    averages+=1
    assert (total,pivots,averages)==(11464,55351,372)
    return total,pivots,averages

if __name__=='__main__':
    audit_chord_diagrams()

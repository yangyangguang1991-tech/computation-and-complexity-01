"""Finite noncyclic checks on coset matching, period steps and the parity obstruction."""
import itertools,json
from collections import Counter
from math import gcd
from itertools import product,combinations,permutations


def cosets():
    H=list(product(range(5),repeat=2))
    def add(x,y):
        return ((x[0]+y[0])%5,(x[1]+y[1])%5)
    def scale(x,i):
        return (x[0]*i%5,x[1]*i%5)
    lines=list({frozenset(scale(x,i) for i in range(5)) for x in H if x!=(0,0)})
    counts=Counter()
    for K,T in permutations(lines,2):
        for u,v in product(H,repeat=2):
            assert len({add(k,u) for k in K}&{add(t,v) for t in T})==1
            counts['cosets']+=1
        # x=0,1 ; y=0,1,2. All graph maps having one coordinate in
        # K determined by x, the other in T determined by y, both varying.
        for x in permutations(K,2):
            for y in product(T,repeat=3):
                if len(set(y))<2:
                    continue
                f=[[add(a,b) for b in y] for a in x]
                steps={add(f[1][l],scale(f[0][j],-1)) for j,l in permutations(range(3),2)}
                assert steps-K-T
                counts['tables']+=1
    counts['lines']=len(lines)
    return dict(counts)


def walks():
    # Graph constraints: F(u,h)=F(v,h-d) for every pair of different low classes.
    # Then F must be constant in u at each h, except when both periods are even.
    result=[]
    for p,h in [(2,5),(3,5),(2,3),(3,2),(2,2)]:
        group=list(product(range(h),repeat=2))
        good=bad=0
        for d in group:
            vertices=list(product(range(2*p),group))
            parent={v:v for v in vertices}
            def find(v):
                while parent[v]!=v:
                    v=parent[v]
                return v
            for u,x in vertices:
                for v in range(2*p):
                    if (v-u)%p:
                        y=tuple((a-b)%h for a,b in zip(x,d))
                        parent[find((u,x))]=find((v,y))
            passed=all(len({find((u,x)) for u in range(2*p)})==1 for x in group)
            if passed: good+=1
            else: bad+=1
        assert bad==(3 if p==h==2 else 0)
        result.append(dict(p=p,h=h,passed=good,failed=bad))
    return result


if __name__=='__main__':
    print(json.dumps(dict(affine=cosets(),steps=walks()),sort_keys=True))

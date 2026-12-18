"""Independent finite checks on the prefix argument, the lifting lemma, and the arithmetic."""
from itertools import product,permutations,combinations
from math import gcd,prod
from collections import Counter
from finite_profiles import profile
import json


def check_graphs():
    # Sources and targets both have two levels. Stronger changes (first differing
    # digit 1) imply reach at the weaker output threshold (second digit).
    arrows=list(permutations(range(3),2))
    mats=[(u,v) for u in range(3) for v in range(u,3)] # 2 means no target
    tested=cyclic=0
    for row in product(mats,repeat=6):
        reach=[[False]*6 for i in range(6)]
        direct=[[False]*6 for i in range(6)]
        for i in range(3):
            reach[2*i][2*i+1]=True
        for (i,j),m in zip(arrows,row):
            for x in range(2):
                for y in range(m[x],2):
                    reach[2*i+x][2*j+y]=direct[2*i+x][2*j+y]=True
        def short():
            for a in range(6):
                for b in range(6):
                    if not direct[a][b]:
                        continue
                    if direct[b][a]:
                        return True
                    for c in range(6):
                        if direct[b][c] and direct[c][a] and len({a//2,b//2,c//2})==3:
                            return True
            return False
        for h in range(6):
            for a in range(6):
                if reach[a][h]:
                    for b in range(6):
                        reach[a][b]|=reach[h][b]
        got=any(reach[i][i] for i in range(6))
        assert got==short()
        tested+=1
        cyclic+=got
    return dict(tested=tested,cyclic=cyclic,ordered=tested-cyclic)


def lift():
    out=[]
    for p,c in [(2,2),(3,3),(5,3)]:
        needed=failed=0
        for t in product(range(c),repeat=2*p):
            if t[0]==t[p]:
                continue
            needed+=1
            if not any(t[i]!=t[p+j] for i in range(p) for j in range(p) if i!=j):
                failed+=1
        assert bool(failed)==(p==2)
        out.append(dict(parts=p,colors=c,pairs=needed,failed=failed))
    # Check connectivity on five products of complete multipartite graphs.
    def connected(edges,n):
        seen={0}
        while True:
            old=len(seen)
            for a,b in edges:
                if a in seen or b in seen:
                    seen.add(a);seen.add(b)
            if len(seen)==old:
                return old==n
    cnt=0
    for shape in [(2,9),(4,3,5),(8,9,5),(9,25),(2,3,5,7)]:
        vertices=list(product(*(range(m) for m in shape)))
        ps={2:2,3:3,4:2,5:5,7:7,8:2,9:3,25:5}
        mods=[ps[m] for m in shape]
        edges=[(a,b) for a,b in combinations(range(len(vertices)),2)
               if all((u-v)%p for u,v,p in zip(vertices[a],vertices[b],mods))]
        assert connected(edges,len(vertices))
        cnt+=len(edges)
    return out,cnt


def independent():
    # Enumerate prime labels and allocate exponents. A second computation
    # constructs every permissible six-prime core and every possible prefix.
    primes=(2,3,5,7,11,13,17)
    ntests=nstops=0
    def blocks(k):
        if k==0:
            yield ()
            return
        for old in blocks(k-1):
            for a in range(max(old,default=-1)+2):
                yield old+(a,)
    shapes={}
    for h in range(1,len(primes)+1):
        cases=fail=0
        for parts in blocks(h):
            for extra in (0,1):
                pp=[p**(1+int(extra and i in (0,h-1))) for i,p in enumerate(primes[:h])]
                q=[prod(m for a,m in zip(parts,pp) if a==i) for i in range(max(parts)+1)]
                n=prod(q)
                wanted={n}
                for six in combinations(range(h),6):
                    if 3 not in Counter(parts[i] for i in six).values():
                        continue
                    ranges=[range((2 if x>p else 1)+1-(j in six)) for j,(p,x) in enumerate(zip(primes,pp))]
                    for ex in product(*ranges):
                        wanted.add(prod(p**a for p,a in zip(primes,ex)))
                got=profile(q)
                assert sorted(wanted)==got["terminals"] and got["guaranteed"]==(wanted=={n})
                ntests+=1;nstops+=len(wanted);cases+=1;fail+=len(wanted)>1
        shapes[h]=[cases,fail]
    return dict(profiles=ntests,terminals=nstops,breakdown=shapes)


if __name__=='__main__':
    tests,edges=lift()
    print(json.dumps(dict(levels=check_graphs(),lifting=tests,edges=edges,counts=independent()),separators=(',',':')))

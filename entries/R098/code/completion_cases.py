"""Independent arithmetic checks for the small graph and the hole profiles.
All bounds are necessary conditions, not existence tests. No external dependencies."""
from math import comb
from fractions import Fraction as Q
from pathlib import Path
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
import json

@lru_cache(None)
def F(n):
    return max([0]+[i+F(i)+F(n-i) for i in range(1,n//2+1)])
@lru_cache(None)
def graphbound(n):
    return min(F(2*n)//2,max([F(n)]+[g+2*(n-g)+graphbound(n-g) for g in range(9,n+1,2)]))
def kernel():
    # Directly iterate all balanced sign characters on radial representatives
    ks=[]
    level=[sum(1<<i for i in s) for s in combinations(range(16),8)]
    for i in (0,2,4,6,8,10,12,14,16):
        ks.append(Q(sum((-1)**(a&((1<<i)-1)).bit_count() for a in level),len(level)))
    assert ks[:5]==[1,-Q(1,15),Q(1,65),-Q(1,143),Q(7,1287)]
    assert ks==ks[::-1]
    return ks[:5]
def profiles(size,inside,k):
    # Enumerate all integral profiles, using only the third-divisibility of a.
    v=[int(t*6435) for t in k]
    assert [Q(t,6435) for t in v]==k
    out=[]
    for a in range(0,size-inside+1,3):
        for b in range(size-inside-a+1):
            for c in range(size-inside-a-b+1):
                d=size-inside-a-b-c
                if sum(x*y for x,y in zip((inside,a,b,c,d),v))==0:
                    out.append((a,b,c,d))
    return out
def check():
    k=kernel()
    g=[]
    for B in range(1,29,2):
        options=[]
        for b in range(1,graphbound(B)+1):
            w=56-8*B+2*b
            if w<0:continue
            if w and 1+(w-1)*k[1]>2*b*k[2]:continue
            # Upper degree sum via triangle freedom and degree cap eight
            feasible=[s for s in range(2,min(16,B,b+1)+1)
              if 1+(2*s-3)*k[1]+(b-s+1)*(k[1]+k[2])<=w*k[2]]
            if feasible:options.append((b,w,min(feasible)))
        g.append(dict(B=B,F=F(B),double=F(2*B)//2,upper=graphbound(B),options=options))
    assert [(r['B'],b) for r in g for b,w,s in r['options']]==[(7,7),(7,8),(7,9),(9,8),(9,13),(11,16)]
    P={str(v):{'in':profiles(v,1,k),'out':profiles(v,0,k)} for v in (16,32,48)}
    assert all(a<=9 for p in P.values() for a,b,c,d in p['out'])
    assert all(a>=12 and (a>12 or b<=2) and (a>=21 or b<=18)
               for p in P.values() for a,b,c,d in p['in'])
    # Cross-check the local triple argument without using the case split from the proof.
    tested={}
    for length,pp in P.items():
        L=int(length)
        for m in (2,4,6):
            cnt=0
            if m==2:
                assert all(a!=8 for a,b,c,d in pp['in'])
                continue
            candidates=[(a-(m-1),b) for a,b,c,d in pp['in'] if a>=15]
            for pairs in combinations_with_replacement(candidates,m):
                total=sum(q for q,b in pairs)
                for t in range(max(q for q,b in pairs),L-m+1):
                    if any(t-q>b for q,b in pairs):continue
                    # tj is the number of triples meeting the m hole indices in j points.
                    for t3 in range(min(t,comb(m,3))+1):
                        for t2 in range(min(t-t3,comb(m,2)*(m-2)-3*t3)+1):
                            t1=total-2*t2-3*t3
                            t0=t-t1-t2-t3
                            if min(t0,t1)<0:continue
                            missing=16-m
                            if t1+2*t2+3*t3!=total:continue
                            # All mixed pairs are covered. Outside vertices have an upper degree.
                            if 2*(t1+t2)<m*missing:continue
                            if 3*t0+2*t1+t2>(9-m)*missing:continue
                            cnt+=1
            tested[length+'_'+str(m)]=cnt
            assert cnt==0
    return dict(passed=True,kernel=[str(v) for v in k],graph_bounds=g,hole_profiles=P,
                triple_solutions=tested)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled')
    out=check()
    print(out['graph_bounds'],out['triple_solutions'])
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')

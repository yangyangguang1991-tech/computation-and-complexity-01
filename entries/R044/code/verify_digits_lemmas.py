"""Finite stress tests of the slicing arguments, using counts and alternating sums only."""
from itertools import product,permutations,combinations
from collections import Counter
import json


def grid(R,C,H):
    # P records a binary color of the p-coordinate. Z records H times the
    # conditional probability of a chosen z-value. Each varying line of P
    # forces Z to be constantly 0 or constantly H on that line.
    rows = [list(range(C*i,C*(i+1))) for i in range(R)]
    cols = [list(range(i,R*C,C)) for i in range(C)]
    stats=Counter()
    for low in product(range(2),repeat=R*C):
        if min(low)==max(low):
            continue
        vr=[r for r in rows if len({low[i] for i in r})>1]
        vc=[c for c in cols if len({low[i] for i in c})>1]
        if vr and vc:
            fixed={i for line in vr+vc for i in line}
            rest=sorted(set(range(R*C))-fixed)
            for v in (0,H):
                for extra in product(range(H+1),repeat=len(rest)):
                    if all(z==v for z in extra):
                        continue
                    d=[v]*(R*C)
                    for j,z in zip(rest,extra):
                        d[j]=z
                    assert len({sum(d[i] for i in r) for r in rows})>1
                    assert len({sum(d[i] for i in c) for c in cols})>1
                    stats["both_inputs"]+=1
        else:
            lines=vr or vc
            assert len(lines)==(R if vr else C)
            for vals in product((0,H),repeat=len(lines)):
                if len(set(vals))==1:
                    continue
                d=[None]*(R*C)
                for val,line in zip(vals,lines):
                    for i in line:
                        d[i]=val
                assert all(v in (0,H) for v in d)
                assert len({sum(d[i] for i in line) for line in lines})>1
                stats["one_input"]+=1
    return dict(rows=R,columns=C,mass=H,**stats)


def binary(Y,H):
    # Two slices z=0,1 with x fixed to distinct values 0,1; a third x=2 is missing.
    # The two parity classes in each slice may carry arbitrary nonnegative counts.
    counts=[v for v in product(range(H+1),repeat=Y) if sum(v)==H]
    pairs=[(a,b) for a in counts for b in counts if sum(r+s>0 for r,s in zip(a,b))>1]
    def separated(a,b):
        return sum(i*j for i,j in zip(a,b))==H*H
    survivors=[]
    for a,b in pairs:
        for c,d in pairs:
            if not (separated(a,d) and separated(b,c)):
                continue
            tab={(p,z,y,z):v for z,layer in enumerate(((a,b),(c,d)))
                 for p,row in enumerate(layer) for y,v in enumerate(row)}
            # Axis order P,X,Y,Z. Test all actual pairs of Y values.
            score=max(abs(sum((-1)**sum(bits)*tab.get((bits[0],2*bits[1],yy[bits[2]],bits[3]),0)
                              for bits in product(range(2),repeat=4))) for yy in combinations(range(Y),2))
            assert score==2*H
            survivors.append(score)
    assert len(survivors)==Y*(Y-1)
    return dict(y=Y,mass=H,candidates=len(pairs)**2,avoiding_unit=len(survivors),
                min_alternating_sum=min(survivors))


def merger(cells,X,S):
    # For every nonconstant X(t) and every nonconstant binary Y(t,s),
    # find a selector s=g(X(t)) keeping both s and the selected Y nonconstant.
    assert S>=3
    cases=0
    worst=10**9
    for x in product(range(X),repeat=cells):
        if len(set(x))<2:
            continue
        tests={sum(1<<(S*t+g[u]) for t,u in enumerate(x))
               for g in product(range(S),repeat=X) if len({g[u] for u in x})>1}
        for y in range(1,2**(cells*S)-1):
            n=sum((y & b)!=0 and (y & b)!=b for b in tests)
            assert n
            worst=min(worst,n)
            cases+=1
    return dict(cells=cells,x=X,s=S,instances=cases,minimum_selectors=worst)


def other_side(X,width):
    # Each x has width options, two binary output coordinates u and v.
    # Demand that u varies on every x-slice and v is not globally constant.
    # It suffices to represent each slice by its nonempty support.
    labels=list(product(range(2),repeat=2))
    supports=[c for j in range(2,min(width,4)+1) for c in combinations(labels,j)
              if len({u for u,v in c})==2]
    tested=0
    for grid in product(supports,repeat=X):
        if len({v for c in grid for u,v in c})==1:
            continue
        assert any(u!=r and v!=s for a,b in combinations(grid,2) for u,v in a for r,s in b)
        tested+=1
    return dict(x=X,width=width,instances=tested)


def countercheck():
    # Distinct ambient primes X=3,S=2 alone do not give a connected product:
    # the image of x may use just 0 and 1. This case must use the other side.
    x=(0,0,1,1)
    y=((0,1),(0,1),(1,0),(1,0))
    total=0
    for g in product(range(2),repeat=3):
        if len({g[u] for u in x})==2:
            assert len({y[i][g[a]] for i,a in enumerate(x)})==1
            total+=1
    return dict(x_domain=3,s_domain=2,x_image=sorted(set(x)),failed_naive_selectors=total)


if __name__=="__main__":
    print(json.dumps(dict(grids=[grid(2,3,5),grid(3,5,2)],
                          binary=[binary(3,1),binary(3,4),binary(5,2)],
                          mergers=[merger(4,2,3),merger(3,3,5),merger(3,5,3)],
                          opposite=[other_side(3,4),other_side(5,4)],
                          negative_control=countercheck()),indent=2))

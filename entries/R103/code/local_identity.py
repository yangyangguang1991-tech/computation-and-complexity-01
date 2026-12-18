"""Exhaustive coefficient comparison for four sites. No external library.
A nonzero trace of four weight-at-most-two operators cannot use >4 sites.
Use a literal single-site multiplication table and integer polynomial arithmetic.
"""
from itertools import combinations,product
from collections import Counter
from pathlib import Path
from math import comb
import json

def run():
    # 0,1,2,3 stand for I,X,Y,Z. XOR gives the product ignoring phase.
    # Entries are powers of i, e.g. XY=iZ, YX=-iZ.
    phases=((0,0,0,0),(0,0,1,3),(0,3,0,1),(0,1,3,0))
    p=4
    nodes=range(5)
    edges=list(combinations(nodes,2))
    def var(i,j,a,b):
        return ((a+1)<<(2*(i-1)) if i else 0) ^ ((b+1)<<(2*(j-1)) if j else 0)
    def ids(i):return range(3 if i else 1)
    terms={(i,j):[var(i,j,x,y) for x in ids(i) for y in ids(j)] for i,j in edges}
    letters=sum(terms.values(),[])
    eligible=set(letters)
    assert len(letters)==len(eligible)==66
    P=[[sum(phases[(u>>i)&3][(v>>i)&3] for i in (0,2,4,6)) for v in range(256)] for u in range(256)]
    real=Counter()
    imag=Counter()
    words=0
    for a,b,c in product(letters,repeat=3):
        d=a^b^c
        if d not in eligible:continue
        key=tuple(sorted([a,b,c,d]))
        t=(P[a][b]+P[a^b][c]+P[d][d])%4
        (imag if t%2 else real)[key]+=1 if t<2 else -1
        words+=1
    assert not any(imag.values())
    graph=Counter()
    def add(c,*v):graph[tuple(sorted(v))]+=c
    # 3 S^2
    for a,b in product(letters,repeat=2):add(3,a,a,b,b)
    def cycle(coef,i,j,k,l):
        for a,b,c,d in product(ids(i),ids(j),ids(k),ids(l)):
            add(coef,var(i,j,a,b),var(j,k,b,c),var(k,l,c,d),var(l,i,d,a))
    for i,j,k,l in combinations(nodes,4):
        cycle(24,i,j,k,l)
        cycle(24,i,j,l,k)
        cycle(24,i,k,j,l)
    for i,j in edges:
        cycle(-2,i,j,i,j)
        for k in nodes:
            if k in (i,j):continue
            # -4 times the contraction loss for i-k-j
            for a in terms[tuple(sorted([i,k]))]:
                for b in terms[tuple(sorted([j,k]))]:add(-4,a,a,b,b)
            cycle(4,i,k,j,k)
            if not i:continue
            # -8 times cofactor(i,j) paired with the product on i-k-j
            for a,b,c in product(ids(i),ids(j),ids(k)):
                d,e=(a+1)%3,(a+2)%3
                u,v=(b+1)%3,(b+2)%3
                x,y=var(i,k,a,c),var(k,j,c,b)
                add(-8,x,y,var(i,j,d,u),var(i,j,e,v))
                add(8,x,y,var(i,j,d,v),var(i,j,e,u))
    poly=lambda d:{k:x for k,x in d.items() if x}
    assert poly(real)==poly(graph)
    return dict(passed=True,qubits=p,variables=len(letters),possible_quartics=comb(len(letters)+3,4),
        ordered_words_with_scalar_product=words,nonzero_coefficients=len(poly(real)),imaginary_coefficients=len(poly(imag)),
        coefficient_histogram=dict(sorted(Counter(poly(real).values()).items())))
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    obj=run()
    print(obj)
    Path(__file__).with_suffix('.json').write_text(json.dumps(obj,indent=2)+'\n',encoding='utf8')

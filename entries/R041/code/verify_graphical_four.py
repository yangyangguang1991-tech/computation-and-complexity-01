"""Rational certificate for the full four-round minimax problem."""

from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import comb
import json


# Coordinates are the first three normalized traces, polynomial in h=tr(K)/3.
CURVES = {
    'H': ((0,1),(0,0,1),(1,-3,3)),
    'N': ((0,1),(F(1,2),-1,F(15,2)),(F(1,4),F(3,4),F(-45,4),F(117,4))),
    'P': ((0,1),(2,-4,3),(-2,12,-18,9)),
}
CUTS = {
    'H': (F(0),F(3,14),F(1,2),F(1)),
    'N': (F(0),F(1,6),F(1,5),F(1,3)),
    'P': (F(1,3),F(1)),
}
TARGET = F(19,112)


def bernstein(points, left, right):
    def value(x):
        return sum(a*x**j for j,a in enumerate(points))
    def slope(x):
        return sum(j*a*x**(j-1) for j,a in enumerate(points) if j)
    step = (right-left)/3
    return (value(left),value(left)+step*slope(left),value(right)-step*slope(right),value(right))


def spectral_trace(tag,h):
    t = (3*h-1)/2
    delta = {'H':-(1-t)**2/3,'N':(1+2*t)**2,'P':(1-t)**2}[tag]
    return (h,(1+2*(t*t+delta))/3,(1+2*(t**3+3*t*delta))/3)


def grid_controls(rect1,rect2):
    """A second route, from actual spectral invariants at interior rational nodes."""
    span = [F(0),F(1,3),F(2,3),F(1)]
    basis = [[comb(3,k)*x**k*(1-x)**(3-k) for k in range(4)] for x in span]
    aug = [row+[F(i==j) for j in range(4)] for i,row in enumerate(basis)]
    for i in range(4):
        pivot=aug[i][i]
        assert pivot
        aug[i]=[v/pivot for v in aug[i]]
        for j in range(4):
            if i!=j:
                c=aug[j][i]
                aug[j]=[a-c*b for a,b in zip(aug[j],aug[i])]
    inv=[r[4:] for r in aug]
    def samples(seg):
        tag,a,b=seg
        return [spectral_trace(tag,a+(b-a)*x) for x in span]
    z=[[2*a*d+2*b*e+c*f-TARGET for d,e,f in samples(rect2)] for a,b,c in samples(rect1)]
    return [[sum(inv[i][s]*z[s][t]*inv[j][t] for s,t in product(range(4),repeat=2))
             for j in range(4)] for i in range(4)]


def four_paths(a,b,w):
    states=list(product(range(3),repeat=2))
    survivors=[v for v in states if v!=w]
    weights=[1]*8
    for _ in range(3):
        weights=[sum(a[(x-i)%3]*b[(y-j)%3]*k for (x,y),k in zip(survivors,weights))
                 for i,j in survivors]
    return F(sum(weights),9*(sum(a)*sum(b))**3)


def verify():
    segments=[(tag,a,b) for tag,cuts in CUTS.items() for a,b in zip(cuts,cuts[1:])]
    minimum=None
    zeros=[]
    count=0
    for i,j in combinations_with_replacement(range(len(segments)),2):
        tag,a,b=segments[i]
        letter,c,d=segments[j]
        x=list(zip(*(bernstein(poly,a,b) for poly in CURVES[tag])))
        y=list(zip(*(bernstein(poly,c,d) for poly in CURVES[letter])))
        box=[[2*u[0]*v[0]+2*u[1]*v[1]+u[2]*v[2]-TARGET for v in y] for u in x]
        assert box==grid_controls(segments[i],segments[j])
        for k,l in product(range(4),repeat=2):
            value=box[k][l]
            assert value>=0
            if value:
                minimum=value if minimum is None else min(minimum,value)
            else:
                zeros.append([i,j,k,l])
            count+=1
        for face1,face2 in product((-1,0,3),repeat=2):
            positives=[box[k][l]>0 for k,l in product(range(4),repeat=2)
                       if face1 in (-1,k) and face2 in (-1,l)]
            if any(positives):
                continue
            assert face1 in (0,3) and face2 in (0,3)
            assert (tag,(a,b)[face1//3],letter,(c,d)[face2//3])==('H',F(3,14),'N',0)
    optimum=F(193,336)
    witnesses=0
    for partner in ((3,11,0),(3,0,11)):
        for p,q in (((0,1,1),partner),(partner,(0,1,1))):
            for target in product(range(3),repeat=2):
                assert four_paths(p,q,target)==optimum
                witnesses+=1
    assert F(7,12)-optimum==F(1,112)
    return dict(four_round_survival=str(optimum),hit_probability=str(1-optimum),
                previous_clock_survival='7/12',gain_over_clock='1/112',
                rectangles=28,coefficients=count,smallest_positive=str(minimum),
                zero_controls=zeros,equality_pairs=4,direct_target_checks=witnesses)


if __name__=='__main__':
    print(json.dumps(verify(),indent=2))

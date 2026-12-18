"""Rational certificates. All numerical assertions use integers or fractions."""
from fractions import Fraction as Q
from math import isqrt
from itertools import combinations
import json

def expneg(z):
    # Enclose exp(-z). exp(1)>2, so 2^-48 suffices above 48.
    assert z >= 0
    if z >= 48:
        return Q(0),Q(1,2**48)
    unit=10**22
    term=total=Q(1)
    for i in range(1,19):
        term *= -z/(64*i)
        total += term
    lo=int((total-term)*unit)
    hi=int(total*unit)+1
    for _ in range(6):
        lo=lo*lo//unit
        hi=(hi*hi+unit-1)//unit
    return Q(lo,unit),Q(hi,unit)

def floor6(t):
    return (t*10**6).__floor__()

# loss lower bound per fibre a*s-b, then divide by 9
ab=[(218,711),(299,1195),(740,5180)]
def local():
    table=[]
    for s in range(4,15):
        z=Q([118,141,141,150,149,144,137,129,122,117,113][s-4],1000)
        def cost(k):
            if k<=1: return Q(0)
            d=max(k,2*k-3)
            w=Q(isqrt(10**24//d),10**12)
            assert d*w*w<=1
            return k-1-Q(k*(k-1),d)+2*z*k*(k-1)*w
        v=min(cost(i)+cost(j)+cost(s-i-j) for i in range(s+1)
              for j in range(i,s+1) if j<=s-i-j)-s*(s-1)*z*z
        need=max(Q(a*s-b,1000) for a,b in ab)
        assert v>need,(s,v,need)
        table.append([s,int(1000*z),floor6(v),floor6(need)])
    for a,b in ab:
        assert a*3<=b and 15*a-b<=6000 and a<1000
    return table

# lines in y: all come from r=2 except for the tangent at s=9 for r=3
lines=[(Q(0),Q(0)),(Q(1),Q(-1)),(Q(3,32),Q(-15,32*27))]
lines += [(Q(a,1000),-Q(b,9000)) for a,b in ab]
def L(y): return max(a*y+b for a,b in lines)
def loss(x): return 1-x+L(x)+L(x/3)+L(x/9)

def corners(end):
    nodes={Q(1),end}
    for h in range(3):
        for (a,b),(c,d) in combinations(lines,2):
            if a==c: continue
            x=3**h*(d-b)/(a-c)
            if 1<x<end and L(x/3**h)==a*x/3**h+b: nodes.add(x)
    return sorted(nodes)

def converse():
    rows=[]
    for x in corners(Q(3)):
        # ideal coverage minus Poisson at 7x/5; high tail <=0 by e^-z<=1-z+z^2/2.
        total=Q(0)
        for h in range(-3,10):
            y=x*Q(3)**(-h)
            total+=expneg(7*y/5)[1]-1+min(y,Q(1))
        # for h<=-4 use exp(-7*3^r/5) <= 2^(-100-(r-4))
        gap=loss(x)-total-Q(1,2**99)
        assert gap>Q(1,1000),(x,gap)
        rows.append([str(x),floor6(gap)])
    vals=[(loss(x)-x/42,x) for x in corners(Q(63,20))]
    v,x=min(vals)
    assert v>Q(7,10000),(v,x)
    return dict(poisson=rows,count=[str(x),floor6(v)])

def miss(x):
    y=min(x,1/x)
    f=y/3-y*y/(3*(9+y))
    return f if x>1 else 1-x+x*f

def upper():
    c=Q(193,200)
    intervals=[(Q(1),Q(121,100),0,3),(Q(121,100),Q(4,3),1,0),
               (Q(4,3),Q(2),1,1),(Q(2),Q(3),2,0)]
    out=[]
    for l,r,a,b in intervals:
        count=-(-(r-l)*24//1)
        vals=[]
        for k in range(count+1):
            s=l+(r-l)*Q(k,count)
            gap=Q(0)
            for h in range(-9,10):
                x=Q(3)**(-h)
                gap+=expneg(s*x/c)[0] - miss(x)**a*miss(x/3)**b*expneg((s-a-Q(b,3))*x)[1]
            vals.append(gap)
        # h<=-10: any selected block misses <= 1/x; h>=10: loss <= 3x/c.
        tail=Q(1,2*3**9)*(1+3/c)
        # second derivative <= 2, linear interpolation gap at most mesh^2/4.
        v=min(vals)-tail-Q(1,4*24**2)
        assert v>Q(1,1000),(l,v)
        out.append(dict(left=str(l),right=str(r),big=a,small=b,
                        nodes=len(vals),min_node=floor6(min(vals)),lower=floor6(v)))
    return out

if __name__=='__main__':
    assert __debug__
    print(json.dumps(dict(unit='1e-6, rounded down',fibre=local(),converse=converse(),blocks=upper()),indent=2))

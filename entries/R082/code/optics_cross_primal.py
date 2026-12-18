"""Rigorous primal certificate for the Hermite threshold, using only integers and fractions."""
from fractions import Fraction as F
from math import factorial, isqrt
import json

if not __debug__:
    raise RuntimeError("Run without -O.")
D=200
W=10**9
data=[[248,119639994690],[253,-106984284211],[258,-33353776766],[273,20863692451],[313,8809636],[318,660085155],[358,1561320],[363,89294863],[413,20573140],[418,4179451],[453,17983807],[458,5002539],[483,22553767],[488,1991489],[528,-14179349],[583,733201],[588,2010943],[603,4729750],[653,-426493],[698,3516960],[733,1613364],[738,1596540],[798,-333734],[843,6699],[848,332636],[868,318582],[913,-137088],[963,246041],[993,310619]]
assert data[0][0]==248 and all(248<=x<=1000 for x,b in data)

def atan(n,N):
    return sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(N+1))

def sqrt_floor(q):
    s=10**45
    return F(isqrt(q.numerator*s*s//q.denominator),s)

def exp_bounds(y):
    assert 0<=y<=F(25,2)
    term=F(1)
    v=term
    for j in range(1,101):
        term*=y/j
        v+=term
    return v, v+2*term*y/101

lo=sqrt_floor(8*atan(5,41)-2*atan(239,40))
hi=sqrt_floor(8*atan(5,40)-2*atan(239,41))+F(1,10**45)
def mills(x):
    y=x*x/2
    # Integral from zero to x by two Taylor partial sums for exp(-t^2/2).
    term=x
    s=term
    for i in range(1,101):
        term*=-y/i
        s+=term/(2*i+1)
    a,b=exp_bounds(y)
    assert lo>s
    return a*(lo-s), b*(hi-s+term/201)

left=right=mass=F(0)
for X,B in data:
    x,b=F(X,D),F(B,W)
    low,high=mills(x)
    assert low<high
    left+=min(b*low,b*high)
    right+=max(b*low,b*high)
    mass+=abs(b)*exp_bounds(x*x/4)[1]
assert F("0.99999")<left<right<F("1.00001")
assert mass<422

prev=[0]*len(data)
curr=[1]*len(data)
denom2=W*W
for n in range(1,3601):
    # curr_i = D^(n-1) He_(n-1)(X_i / D)
    total=sum(b*p for (_,b),p in zip(data,curr))
    assert (1000*total)**2 < 999**2 * denom2,n
    prev,curr=curr,[x*p-(n-1)*D**2*t for (x,b),p,t in zip(data,curr,prev)]
    denom2*=D**2*(n+1)

# The Sonin energy bound in the note applies to all n>=3601.
assert 422**4*3601**2*100**4 < 3601**3*(3601-7)**2*92**4
print(json.dumps(dict(status="pass",threshold="1.24",knots=len(data),
    f0_interval=["0.99999","1.00001"],absolute_weight_bound=422,
    finite_through=3600,finite_bound="0.999",tail_bound="0.92"),indent=2))

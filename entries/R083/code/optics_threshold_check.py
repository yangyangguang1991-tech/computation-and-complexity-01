"""Rational intervals for the first four single-exchange transitions.
Run with standard Python 3.11+, without -O. No LP solver is required."""
from fractions import Fraction as F
from math import prod, factorial, isqrt
import json

if not __debug__:
    raise RuntimeError("Enable assertions.")
N=64
S=10**42
inputs=[(16437513,()), (10513536,(3,)), (8021218,(2,5)), (6674961,(2,5,8))]

def weights(c):
    result={}
    for i in range(1,N+2):
        h=isqrt(factorial(i)*S*S)
        result[i]=(S/c**i/(h+1),S/c**i/h)
    return result

def bounds(m,roots):
    a=F(m,10**7)
    b=F(m+1,10**7)
    assert a>F(3,5)
    lo,hi=weights(a),weights(b)
    def poly(n):
        return F(prod(j-n for j in roots),prod(roots))
    def card(n,j):
        return F(n*prod(n-i for i in roots if i!=j),
                 j*prod(j-i for i in roots if i!=j))
    # At the left endpoint the polynomial minimizes the truncated objective.
    for j in roots:
        L=H=F(0)
        for n in range(1,N+1):
            if n in roots: continue
            v=card(n,j)*(1 if poly(n)>0 else -1)
            x,y=lo[n]
            L+=min(x*v,y*v)
            H+=max(x*v,y*v)
        assert max(abs(L),abs(H))<lo[j][0]
    lower=sum(lo[n][0]*abs(poly(n)) for n in range(1,N+1))
    upper=sum(hi[n][1]*abs(poly(n)) for n in range(1,N+1))
    p=len(roots)
    # For n>N, |P(n)|<= n^p and successive majorants have ratio <1/2.
    assert 4*F(N+2,N+1)**(2*p)<b*b*(N+2)
    upper+=2*(N+1)**p*hi[N+1][1]
    assert lower>1 and upper<1,(m,roots,float(lower),float(upper))
    return dict(index=1+p,left_scaled=m,right_scaled=m+1,roots=roots)
print(json.dumps(dict(status='pass',scale=10**7,degree_cutoff=N,intervals=[
    bounds(m,r) for m,r in inputs]),indent=2))

"""Exact arithmetic for the one-variable optimum and radical witness. Python >=3.9."""
from fractions import Fraction as F
from math import comb
import json
if not __debug__:raise RuntimeError("Enable assertions")
H=[108,-108,-72,1,-23,-10,2,5,1]
N=[0,0,12,-8,-4]
B=[216,0,-6,0,48,24,6]
def ev(poly,t):
    u=0
    for a in reversed(poly):u=t*u+a
    return u
def mul(p,q):
    v=[0]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q):v[i+j]+=a*b
    return v
def der(p):return [i*p[i] for i in range(1,len(p))]
assert [a-b for a,b in zip(mul(der(N),B),mul(N,der(B)))]==[0]+[48*x for x in H]
C=[sum(H[j]*comb(8-j,i-j) for j in range(i+1)) for i in range(9)]
assert C==[108,756,2196,3349,2682,736,-480,-432,-96]
assert ev(H,0)>0>ev(H,1)
for j in range(1,24):
    h=F(j,24)
    k=(3-2*h-h*h)/(3+h*h)
    z=2*h/(3+h*h)
    assert k*k+2*k*z+4*z*z==1
    x=1/(1+k*k)
    s=1-x
    y=1-3*s/4
    r=k*(1+k+z)*x
    assert s+k*x<r<1
    U=r+r*x/(r-s)
    G=1+2*k*x
    assert r+r*y/(r+y-1)==G
    assert (U-G)/(3+r)==ev(N,h)/ev(B,h)
a,b=F(0),F(1)
for _ in range(100):
    m=(a+b)/2
    if ev(H,m)>0:a=m
    else:b=m
def bound(p):
    return (sum(x*(a if x>0 else b)**i for i,x in enumerate(p)),
            sum(x*(b if x>0 else a)**i for i,x in enumerate(p)))
nl,nu=bound(N)
dl,du=bound(B)
assert min(nl,dl)>0
lo,hi=nl/du,nu/dl
assert F('0.00959450750')<lo<hi<F('0.00959450752')
x=F(23,26)
s=1-x
r=F(29,52)
q=F(52,185)
tau=r*(1-r)/(r-s)
T=2*r+tau
y=1-3*s/4
assert (r-s)**2>x*s and tau==r and q*T==F(87,185)
assert (tau-(2*x-1))/(T-1)==F(-11,35)
assert q*(r+r*y/(r+y-1))==F(4176,49*185)
assert 69*49**2-407**2==20
assert (35-185*F('0.00958651'))**2>16*69
def show(u,v):
    d=10**17
    return [str(u*d//1),str(-((-v*d)//1))]
print(json.dumps(dict(status='pass',denominator=10**17,h_numerators=show(a,b),
    optimum_numerators=show(lo,hi),descartes=C,radical_integer_margin=20),indent=2))

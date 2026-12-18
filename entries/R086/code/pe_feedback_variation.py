"""Rational interval check of the second variation around the sharp uniform example.
All coefficients are enclosures at fixed denominator SCALE. No external packages.
"""
from math import isqrt
from fractions import Fraction as F
import json
if not __debug__:raise RuntimeError("Run without -O")
SCALE=10**42
def up(x,y):return -(-x//y)
class I:
    def __init__(self,v=0):
        if isinstance(v,I):self.a,self.b=v.a,v.b
        elif isinstance(v,tuple):self.a,self.b=v
        else:
            r=F(v)*SCALE
            self.a,self.b=r//1,-((-r)//1)
        assert self.a<=self.b
    def __neg__(self):return I((-self.b,-self.a))
    def __add__(self,v):
        if isinstance(v,J):return NotImplemented
        v=I(v)
        return I((self.a+v.a,self.b+v.b))
    __radd__=__add__
    def __sub__(self,v):return self+(-v)
    def __rsub__(self,v):return v+(-self)
    def __mul__(self,v):
        if isinstance(v,J):return NotImplemented
        v=I(v)
        r=[x*y for x in (self.a,self.b) for y in (v.a,v.b)]
        return I((min(r)//SCALE,up(max(r),SCALE)))
    __rmul__=__mul__
    def inv(self):
        assert self.a*self.b>0
        return I((SCALE*SCALE//self.b,up(SCALE*SCALE,self.a)))
    def __truediv__(self,v):
        if isinstance(v,J):return NotImplemented
        return self*I(v).inv()
    def __rtruediv__(self,v):return v*self.inv()
    def sqrt(self):
        assert self.a>0
        return I((isqrt(self.a*SCALE),isqrt(self.b*SCALE)+1))
    def inside(self,x,y):
        assert I(x).b<self.a<=self.b<I(y).a,(x,y,self.out())
    def out(self):
        def a(x):return str(F(x,10**14))
        return [a(self.a//10**28),a(up(self.b,10**28))]
class J:
    # Coefficients of 1,e,e^2, NOT derivatives.
    def __init__(self,x=0,y=0,z=0):
        if isinstance(x,J):self.x,self.y,self.z=x.x,x.y,x.z
        else:self.x,self.y,self.z=map(I,(x,y,z))
    def __add__(self,v):
        v=J(v)
        return J(self.x+v.x,self.y+v.y,self.z+v.z)
    __radd__=__add__
    def __neg__(self):return J(-self.x,-self.y,-self.z)
    def __sub__(self,v):return self+(-v)
    def __rsub__(self,v):return v+(-self)
    def __mul__(self,v):
        v=J(v)
        return J(self.x*v.x,self.x*v.y+self.y*v.x,self.x*v.z+self.y*v.y+self.z*v.x)
    __rmul__=__mul__
    def inv(self):
        a=self.x.inv()
        b=-self.y*a*a
        return J(a,b,-a*(self.z*a+self.y*b))
    def __truediv__(self,v):return self*J(v).inv()
    def __rtruediv__(self,v):return v*self.inv()
    def sqrt(self):
        a=self.x.sqrt()
        b=self.y/(2*a)
        return J(a,b,(self.z-b*b)/(2*a))

def cubic(c):return 4+c*(68-c*(85+68*c))
a,b=0,SCALE
while b-a>1:
    m=(a+b)//2
    if cubic(F(m,SCALE))>0:a=m
    else:b=m
assert cubic(F(a,SCALE))>0>cubic(F(b,SCALE))
root=I((a,b))
B=(1+root)/2
def calc(d1=0,w1=0,d2=0,w2=0):
    x,y,d,w=J(B,3),J(B,-1),J(F(1,3),d1,d2),J(F(1,3),w1,w2)
    c0,c1=2*x-1,2*y-1
    s0,s1=(1-c0*c0).sqrt(),(1-c1*c1).sqrt()
    c=(d*s1*c0+s0*c1)/(s0+d*s1)
    s=(1-c*c).sqrt()
    a0,a1=1+s-c*c0,1+s-c*c1
    T=1/(s*(1/a0+3/a1))
    p0,p1=s*T/a0,s*T/a1
    z=(x*y).sqrt()-d*((1-x)*(1-y)).sqrt()
    r=y+(1-y)*(3*d*d-1)/2
    l=(1+r)/2
    L=w*w+2*w*(1-w)*z+(1-w)*(1-w)*l
    k=2*L-1
    u=(1-k*k).sqrt()
    h=w+(1-w)*z
    j=w*z+(1-w)*l
    R=p1*(1+(1-(2*(1+2*r)/3-1)*(2*(1+2*r)/3-1)).sqrt())
    A=p0*(1+u-k*(2*h*h/L-1))/u
    H=p1*(1+u-k*(2*j*j/L-1))/u
    return T,R,A,H,p0

def lin(d,w):
    _,R,A,H,_=calc(d,w)
    return A.y-R.y,H.y-R.y
a,b=lin(0,0)
c,d=lin(1,0)
e,f=lin(0,1)
c,d,e,f=c-a,d-b,e-a,f-b
det=c*f-e*d
def solve(x,y):return (e*y-f*x)/det,(d*x-c*y)/det
d1,w1=solve(a,b)
_,R,A,H,_=calc(d1,w1)
d2,w2=solve(A.z-R.z,H.z-R.z)
T,R,A,H,p=calc(d1,w1,d2,w2)
for v in (T,R,A,H):v.y.inside('-1e-25','1e-25')
for v in (R-A,R-H):v.z.inside('-1e-25','1e-25')
out=dict(d1=d1,w1=w1,d2=d2,w2=w2,det=det,quadratic=T.z-R.z,
         gain=T.x-R.x,price_derivative=p.y,T2=T.z,R2=R.z)
det.inside('0.02528','0.02529')
d1.inside('0.12920','0.12921')
w1.inside('2.15398','2.15400')
d2.inside('-13.864','-13.863')
w2.inside('3.981','3.982')
p.y.inside('0.61641','0.61643')
(T.z-R.z).inside('0.07805','0.07806')
print(json.dumps({k:v.out() for k,v in out.items()},indent=2))

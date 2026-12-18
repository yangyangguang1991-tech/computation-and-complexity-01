"""Interval certificate for the five-vertex case in pe_four_global.md.
Run python -I -B pe_four_global_check.py without optimization.
"""
from math import isqrt
from fractions import Fraction
from functools import lru_cache
if not __debug__:raise RuntimeError("assertions required")
S=10**13
@lru_cache(None)
def cast(x):
    v=Fraction(x)*S
    return I(v//1,-((-v)//1))
def box(x):
    return x if type(x)==I else cast(x)
class I:
    __slots__=("a","b")
    def __init__(self,a,b):
        assert a<=b
        self.a,self.b=a,b
    def __neg__(self):return I(-self.b,-self.a)
    def __sub__(self,v):return self+(-box(v))
    def __rsub__(self,v):return (-self)+v
    def __add__(self,v):
        v=box(v)
        return I(self.a+v.a,self.b+v.b)
    __radd__=__add__
    def __mul__(self,v):
        v=box(v)
        q=(self.a*v.a,self.a*v.b,self.b*v.a,self.b*v.b)
        return I(min(q)//S,-((-max(q))//S))
    __rmul__=__mul__
    def inv(self):
        assert self.a>0
        return I(S*S//self.b,-((-S*S)//self.a))
    def __truediv__(self,v):return self*box(v).inv()
    def __rtruediv__(self,v):return self.inv()*v
    def clip(self):
        assert self.b>=0
        return I(max(0,self.a),self.b)
    def sqrt(self):
        return I(isqrt(max(0,self.a)*S),isqrt(self.b*S)+1)
    def lo(self):return I(self.a,self.a)
    def hi(self):return I(self.b,self.b)
def small(x,y):
    x,y=box(x),box(y)
    return I(min(x.a,y.a),min(x.b,y.b))
def large(x,y):return -small(-box(x),-box(y))
def split(x):
    m=(x.a+x.b)//2
    return I(x.a,m),I(m,x.b)

target=box(".01610")
threshold=box(".00958650")
cuts=[0,36,39]+[Fraction(i,500) for i in range(20000,24050,50)]+[50,55,65,100]
leaves=0
deep=0

def excluded(r,g):
    # A surviving box must allow either a gap >= target or at least nine labels.
    D=((1-r*r)*g/target-5)/5
    K=((1+r)*g/threshold-9)*(1-r)/5-r
    bound=large(D,K)
    if (bound+r*".6").b<0:return True
    F=g*(2-g)
    A=1+g*g*r*r
    R=(9*F-A)/8
    if (16*R-A).a>0:return True
    a=9*g*(1-g)*r/(8*A)
    d=(R/A+a*a).sqrt()
    x=(d-a).clip()
    c=2*r/(1+r*r)
    u=g*(1-r*x)
    if (x*x+(1+x)*large(0,1+5*c-(5+c)*x)/(9*(1+c))-u*(2-u)).b<0:return True
    p=d/(1+a+d)
    e=1-5*p
    if e.b<0:return True
    e=e.clip()
    if e.b>=S or r.a==0:return False
    v=(a+e)/(1-e)
    fl=large("-.6",(a-e)/(1-e))
    if (r*fl-bound).a>0:return True
    H=(1+4*e*e)/(d*d)
    if (H-16).b<0:return True
    H=H.hi()
    M=(H-8+((H-16)*(H-4)).sqrt())/(2*H)
    W=small(1,v+(2*M/3).sqrt())
    k=(1-c)/((1+c*W)+(c+W))
    L0=(1-(1-16/H).sqrt())/2
    p0=d/(d+(1+a*a).sqrt())
    t=p0*a/((1+a*a).sqrt()*(d+(1+a*a).sqrt()))
    base=A/6+5*A*(e*e-a*a)/(6*(1-e)*(1-e))
    slope=(15/(8*(1-e))-2)*g*(1-g)*r
    if (p0-t).a<=0:return False
    for low,high in zip(cuts,cuts[1:]):
        l,h=box(low)/100,small(M,box(high)/100)
        if l.a>h.b:break
        lo=large(fl,(a-1+5*p0-5*t*h)/(5*(p0-t))).lo()
        hi=small(".6",small(v,bound/r)).hi()
        for _ in range(3):
            if hi.b<lo.a:break
            den=1+r*(hi+h)/(1+hi)
            if den.a<=0:return False
            hi=small(hi,bound/r-r*(1-h)/den).hi()
        if hi.b<lo.a:continue
        L=L0
        if (2*l+L0).a>S:
            J=H-1/l
            B=J*(1-l)+3
            disc=B*B-16*J*(1-l)
            if disc.b<0:continue
            L=large(L,(B-disc.sqrt())/(2*J))
        gain=5*k*L/27
        if (base-gain+large((slope+gain)*hi,(slope+gain)*lo)-F).b>=0:
            return False
    return True

def check(r,g,n):
    global leaves,deep
    if excluded(r,g):
        leaves+=1
        deep=max(deep,n)
        return
    assert n<44,(r.a/S,r.b/S,g.a/S,g.b/S)
    if r.b-r.a>30*(g.b-g.a):
        for v in split(r):check(v,g,n+1)
    else:
        for v in split(g):check(r,v,n+1)
check(I(0,S*9//10),I(S*6//100,S*9//100),0)
print("certified leaves",leaves,"maximum depth",deep)

"""Independent fixed-point interval proof and positive visited-mask recurrence.

Only Python's standard library is used. This verifier does not import the
polynomial/Bernstein proof or the inclusion-exclusion transfer program.
"""
from fractions import Fraction
from math import isqrt
import json

S = 10**24


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def fixed(number):
    value = Fraction(str(number))*S
    require(value.denominator == 1, 'exact fixed point')
    return int(value)


def ceiling(n, d):
    return -((-n)//d)


class I:
    """Closed interval of integers denoting endpoints divided by S."""
    __slots__ = ('lo','hi')

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi
        require(lo <= hi, 'interval endpoints')

    @classmethod
    def of(cls, x):
        if isinstance(x,I):
            return x
        n=fixed(x)
        return cls(n,n)

    def __add__(self,other):
        b=I.of(other)
        return I(self.lo+b.lo,self.hi+b.hi)

    __radd__=__add__

    def __neg__(self):
        return I(-self.hi,-self.lo)

    def __sub__(self,other):
        return self+-I.of(other)

    def __rsub__(self,other):
        return -self+other

    def __mul__(self,other):
        b=I.of(other)
        candidates=[x*y for x in (self.lo,self.hi) for y in (b.lo,b.hi)]
        return I(min(candidates)//S,ceiling(max(candidates),S))

    __rmul__=__mul__

    def inv(self):
        require(self.lo*self.hi>0,'inverse across zero')
        return I(S*S//self.hi,ceiling(S*S,self.lo))

    def __truediv__(self,other):
        return self*I.of(other).inv()

    def __rtruediv__(self,other):
        return self.inv()*other

    def mag(self):
        return max(-self.lo,self.hi)

    def mid(self):
        m=(self.lo+self.hi)//2
        return I(m,m)

    def radius(self):
        return ceiling(self.hi-self.lo,2)

    def square_lower(self):
        return 0 if self.lo<=0<=self.hi else min(self.lo**2,self.hi**2)//S


class Jet:
    """Value, t and u gradients, and optionally the three Hessian entries."""
    def __init__(self, value, x=0, y=0, h=None):
        self.v,self.x,self.y=map(I.of,(value,x,y))
        self.h=None if h is None else tuple(map(I.of,h))

    def lift(self,other):
        return other if isinstance(other,Jet) else Jet(other,h=(0,0,0) if self.h else None)

    def __neg__(self):
        return Jet(-self.v,-self.x,-self.y,tuple(-k for k in self.h) if self.h else None)

    def __add__(self,other):
        b=self.lift(other)
        h=tuple(v+w for v,w in zip(self.h,b.h)) if self.h else None
        return Jet(self.v+b.v,self.x+b.x,self.y+b.y,h)

    __radd__=__add__

    def __sub__(self,other):
        return self+-self.lift(other)

    def __rsub__(self,other):
        return -self+other

    def __mul__(self,other):
        b=self.lift(other)
        h=None
        if self.h:
            mixed=(2*self.x*b.x,self.x*b.y+self.y*b.x,2*self.y*b.y)
            h=tuple(a*b.v+self.v*z+q for a,z,q in zip(self.h,b.h,mixed))
        return Jet(self.v*b.v,self.x*b.v+self.v*b.x,self.y*b.v+self.v*b.y,h)

    __rmul__=__mul__

    def inv(self):
        w=self.v.inv()
        slope=-w*w
        h=None
        if self.h:
            curvature=2*w*w*w
            h=tuple(slope*a+curvature*b for a,b in zip(self.h,(self.x*self.x,self.x*self.y,self.y*self.y)))
        return Jet(w,slope*self.x,slope*self.y,h)

    def __truediv__(self,other):
        return self*self.lift(other).inv()

    def __rtruediv__(self,other):
        return self.inv()*other


def G(c,t,u):
    # Group the complex poles into real conjugate pairs directly.
    x=c-t
    y=c-t*t+u
    return 1/(c-1)+4*x/(x*x+u)+2*y/(y*y+4*t*t*u)+2/(c-t*t-u)


def box_g(c,t,u,second=False):
    h=(0,0,0) if second else None
    return G(Jet(c,h=h),Jet(t,x=1,h=h),Jet(u,y=1,h=h))


def halves(a):
    m=a.mid().lo
    return I(a.lo,m),I(m,a.hi)


def bounds(a,b):
    return I(fixed(a),fixed(b))


def independent_global():
    c=bounds('.87753559234','.87753559235')
    cl,ch=I(c.lo,c.lo),I(c.hi,c.hi)
    local_t,local_u=bounds('-.2175','-.2165'),bounds('.166','.1673')
    x0,y0=I.of('-.216946557337065'),I.of('.166658867051754')
    require(G(ch,x0,y0).hi<0,'feasible upper comparison')
    # These inequalities ensure monotonicity of every pole pair up to c=1.
    require((cl-local_t).square_lower()>local_u.hi and
            (cl-local_t*local_t+local_u).square_lower()>(4*local_t*local_t*local_u).hi,
            'unique largest-root branch')
    lower=box_g(cl,x0,y0)
    stack=[(local_t,local_u,0)]
    local_leaves=0
    while stack:
        t,u,d=stack.pop()
        require(d<20,'curvature depth')
        j=box_g(c,t,u,True)
        aa,ab,bb=j.h
        if aa.lo>S and bb.lo>S and (aa.lo-S)*(bb.lo-S)>ab.mag()**2:
            local_leaves+=1
            continue
        if t.radius()>u.radius():
            stack.extend((x,u,d+1) for x in halves(t))
        else:
            stack.extend((t,x,d+1) for x in halves(u))
    # Hessian at least identity, hence minimum >= value minus half squared gradient.
    require(2*lower.v.lo*S > lower.x.mag()**2 + lower.y.mag()**2, 'strict lower support')
    # Bound each boundary from point value, gradient, and squared distance to x0.
    j=box_g(ch,x0,y0)
    dist=min(x0.lo-local_t.lo,local_t.hi-x0.hi,y0.lo-local_u.lo,local_u.hi-y0.hi)
    # Strong convexity: gradient dot d >= -||g||^2 - ||d||^2/4.
    require(4*j.v.lo*S+dist*dist>4*(j.x.mag()**2+j.y.mag()**2),'boundary separation')
    counts={'positive':0,'local':0,'infeasible':0,'simple_radius':0,'splits':0,'depth':0}
    stack=[(bounds('-.5','.817'),bounds(0,'.75'),0)]
    while stack:
        t,u,d=stack.pop()
        counts['depth']=max(counts['depth'],d)
        require(d<110,'global interval exclusion depth')
        if 3*u.lo*S>(S-t.lo)**2:
            counts['infeasible']+=1
            continue
        vmin=t.square_lower()+u.lo
        if S+2*t.lo>=3*ch.lo or vmin>3*ch.hi-2*S:
            # If v<c, 2/(c-v)>1/(1-c); remaining real terms are positive.
            # If v>=c, the double eigenvalue itself gives r>=c.
            counts['simple_radius']+=1
            continue
        if local_t.lo<=t.lo<=t.hi<=local_t.hi and local_u.lo<=u.lo<=u.hi<=local_u.hi:
            counts['local']+=1
            continue
        try:
            j=box_g(ch,t,u)
            centre=G(ch,t.mid(),u.mid())
            if j.v.lo>0 or centre.lo*S>j.x.mag()*t.radius()+j.y.mag()*u.radius():
                counts['positive']+=1
                continue
        except ArithmeticError as exc:
            if str(exc)!='inverse across zero':
                raise
        counts['splits']+=1
        if t.radius()>u.radius():
            stack.extend((x,u,d+1) for x in halves(t))
        else:
            stack.extend((t,x,d+1) for x in halves(u))
    return dict(c_interval=['0.87753559234','0.87753559235'],local_curvature_pieces=local_leaves,subdivision=counts)


def output_range(lo,hi):
    d=S//10**12
    def render(k):
        return str(k//10**12)+'.'+str(k%10**12).zfill(12)
    return [render(lo//d),render(ceiling(hi,d))]


def mask_check():
    t=bounds('-.2169465573371','-.2169465573370')
    u=bounds('.1666588670517','.1666588670518')
    s=I(isqrt(u.lo*S//3),1+isqrt(ceiling(u.hi*S,3)))
    weights=[(1+2*t)/3,(1-t)/3+s,(1-t)/3-s]
    increments=[weights[i%3]*weights[i//3] for i in range(9)]
    # Each visited mask is stored in coordinates relative to the current pair state.
    posmask=range(1,512,2)
    next_mask={}
    for mask in posmask:
        for i in range(9):
            shifted=1
            for j in range(9):
                if mask & (1<<j):
                    k=(j%3-i%3)%3+3*((j//3-i//3)%3)
                    shifted|=1<<k
            next_mask[mask,i]=shifted
    lo,hi=[0]*512,[0]*512
    lo[1]=hi[1]=S
    results={}
    for n in range(2,127):
        a,b=[0]*512,[0]*512
        for mask in posmask:
            if hi[mask]:
                for i,inc in enumerate(increments):
                    k=next_mask[mask,i]
                    a[k]+=lo[mask]*inc.lo
                    b[k]+=hi[mask]*inc.hi
        lo=[x//S for x in a]
        hi=[ceiling(x,S) for x in b]
        if n in (125,126):
            # The failure tail is much smaller than the mass of the absorbing full mask.
            fail=I(sum(lo[:511]),sum(hi[:511]))
            base=1-fail
            acc=I.of(1)
            m=1000000
            while m:
                if m%2:
                    acc=acc*base
                base=base*base
                m//=2
            require(acc.hi<S//2 if n==125 else acc.lo>S//2,'finite median sign')
            results[str(n)]=output_range(acc.lo,acc.hi)
    return dict(median=126,success=results,relative_masks=256)


if __name__=='__main__':
    print(json.dumps(dict(global_certificate=independent_global(),positive_mask_dp=mask_check()),indent=2,sort_keys=True))

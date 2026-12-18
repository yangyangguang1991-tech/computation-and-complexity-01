"""Exact interval, clock, and rational-palette certificates for site.

Python standard library. The previous round's verifier is re-run to enclose the
common-rule optimum. This file uses immutable Fraction interval endpoints.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations
from math import comb, isqrt
import json
from pathlib import Path
from verify_kernel_nonreversible import verified as common_certificate


def check(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


@dataclass(frozen=True)
class I:
    lo: Q
    hi: Q

    def __post_init__(self):
        check(self.lo<=self.hi, 'inverted interval')

    @classmethod
    def of(cls, a,b=None):
        if isinstance(a,I):
            return a
        return cls(Q(a),Q(a if b is None else b))

    def __add__(self, other):
        b=I.of(other)
        return I(self.lo+b.lo,self.hi+b.hi)
    __radd__=__add__

    def __neg__(self):
        return I(-self.hi,-self.lo)

    def __sub__(self,b):
        return self+-I.of(b)
    def __rsub__(self,b):
        return (-self)+b

    def __mul__(self,other):
        b=I.of(other)
        z=[x*y for x in (self.lo,self.hi) for y in (b.lo,b.hi)]
        return I(min(z),max(z))
    __rmul__=__mul__

    def inv(self):
        check(self.lo*self.hi>0,'zero in reciprocal')
        return I(1/self.hi,1/self.lo)

    def __truediv__(self,b):
        return self*I.of(b).inv()
    def __rtruediv__(self,b):
        return self.inv()*b

    def square(self):
        return I(0 if self.lo<=0<=self.hi else min(self.lo**2,self.hi**2),
                 max(self.lo**2,self.hi**2))

    def sqrt(self):
        scale=10**16
        check(self.lo>=0,'negative square root')
        l=self.lo*scale**2
        h=self.hi*scale**2
        lo=isqrt(l.numerator//l.denominator)
        hi=1+isqrt(h.numerator//h.denominator)
        check(Q(lo,scale)**2<=self.lo and self.hi<=Q(hi,scale)**2,'sqrt enclosure')
        return I(Q(lo,scale),Q(hi,scale))

    def outward(self, digits):
        scale=10**digits
        def fixed(n):
            sign='-' if n<0 else ''
            return sign+str(abs(n)//scale)+'.'+str(abs(n)%scale).zfill(digits)
        return [fixed(self.lo*scale//1), fixed(-((-self.hi*scale)//1))]


@dataclass(frozen=True)
class Z:
    re: I
    im: I

    @classmethod
    def of(cls,x):
        return x if isinstance(x,Z) else cls(I.of(x),I.of(0))

    def __add__(self,other):
        y=Z.of(other)
        return Z(self.re+y.re,self.im+y.im)
    __radd__=__add__

    def __neg__(self):
        return Z(-self.re,-self.im)

    def __sub__(self,y):
        return self+-Z.of(y)
    def __rsub__(self,y):
        return Z.of(y)+(-self)

    def __mul__(self,other):
        y=Z.of(other)
        return Z(self.re*y.re-self.im*y.im,self.re*y.im+self.im*y.re)
    __rmul__=__mul__

    def conj(self):
        return Z(self.re,-self.im)

    def inv(self):
        n=self.re.square()+self.im.square()
        return Z(self.re/n,-self.im/n)


def fourier_terms(s,t,base,direction):
    a=base+direction*s
    b=base+direction*t
    zero=Z.of(0)
    # For each representative pole return z, z_s, z_t, z_st.
    return [(a,direction,zero,zero),(b,zero,direction,zero),
            (a*b,direction*b,a*direction,direction*direction),
            (a*b.conj(),direction*b.conj(),a*direction.conj(),direction*direction.conj())]


def curvature_certificate():
    previous=common_certificate()
    base=Z(I.of(*previous['t_interval']),I.of(*previous['u_interval']).sqrt())
    cstar=I.of(*previous['c_interval'])
    direction=Z(I.of('1.5'),I.of(3).sqrt()/2)
    s=I.of(0,'0.0001')
    terms=fourier_terms(s,s,base,direction)
    cband=I.of('.87','.89')
    dc=-1/(cband-1).square()
    ss,st,tt=I.of(0),I.of(0),I.of(0)
    def G(c):
        return 1/(c-1)+2*sum((Z.of(c)-z).inv().re for z,_,_,_ in terms)
    for z,zs,zt,zst in terms:
        check(cband.lo-z.re.hi>max(-z.im.lo,z.im.hi),'strictly decreasing pole pair')
        for_c=(Z.of(cband)-z).inv()
        dc=dc-2*(for_c*for_c).re
        d=(Z.of(cstar)-z).inv()
        d2,d3=d*d,d*d*d
        ss+=4*(zs*zs*d3).re
        tt+=4*(zt*zt*d3).re
        st+=2*(zst*d2+2*zs*zt*d3).re
    check(G(I.of('.87')).lo>0 and G(I.of('.89')).hi<0,'simple Perron branch')
    check(ss.hi < -10 and tt.hi < -10 and max(-st.lo,st.hi)<32,'negative curvature cone')
    check(-100<dc.lo<=dc.hi<0,'root displacement')
    return dict(delta='1/10000',ratio='1/8',squared_gap_factor='1/100',
                Gss=ss.outward(4),Gst=st.outward(4),Gtt=tt.outward(4),Gc=dc.outward(4),
                G_at_087=G(I.of('.87')).outward(4),G_at_089=G(I.of('.89')).outward(4))


def poly_add(*ps):
    out={}
    for p in ps:
        for k,v in p.items():
            out[k]=out.get(k,0)+v
    return {k:v for k,v in out.items() if v}


def poly_mul(*ps):
    out={(0,0):1}
    for p in ps:
        z={}
        for (i,j),a in out.items():
            for (h,k),b in p.items():
                key=(i+h,j+k)
                z[key]=z.get(key,0)+a*b
        out=z
    return {k:v for k,v in out.items() if v}


def clock_certificate():
    # x=1+2t, delta=xy, for the real-spectrum clock partner.
    scalar=lambda a:{(0,0):a}
    h={(1,0):1,(0,0):-1}
    d={(1,1):1}
    v,w=poly_mul(h,h),poly_mul(d,d)
    b=poly_add(v,poly_mul(scalar(-4),w))
    g=poly_add(scalar(5),poly_mul(scalar(4),h,poly_add(v,poly_mul(scalar(12),w))),
               poly_mul(scalar(-1),b,b,b),poly_mul(scalar(6),d,poly_add(poly_mul(scalar(3),v),poly_mul(scalar(4),w))))
    check(all(i>=1 for i,j in g),'x divides clock numerator')
    p={(i-1,j):a for (i,j),a in g.items()}
    def power(i,j,a,b):
        return Q(comb(i,a)*comb(j,b),comb(5,a)*comb(6,b))
    rows=[[sum(v*power(i,j,a,b) for (a,b),v in p.items() if a<=i and b<=j)
           for i in range(6)] for j in range(7)]
    left,right=[],[]
    for row in rows:
        line=row
        while line:
            left.append(line[0])
            right.append(line[-1])
            line=[(a+b)/2 for a,b in zip(line,line[1:])]
    check(min(left)==Q(297,40) and min(right)==5,'two half-rectangle positivity checks')
    return dict(degrees=[5,6],minimum_controls=[str(min(left)),str(min(right))],
                complex_clock_kernels=[[1,1,0],[1,0,1]],real_clock_kernel=[0,1,1],
                partner_denominator=2,cubed_taboo_radius='5/8')


PALETTES={
    2:[[0,10,10],[0,20,0]],
    3:[[0,12,8],[0,20,0],[8,12,0]],
    4:[[0,10,10],[0,17,3],[4,16,0],[9,11,0]],
    5:[[0,10,10],[3,14,3],[4,12,4],[5,15,0],[9,11,0]],
    6:[[0,10,10],[2,14,4],[4,12,4],[4,13,3],[5,14,1],[9,11,0]]}


def perron_pair(p,q):
    states=range(1,9)
    check(sum(p)==sum(q)==20,'palette weights')
    b=[[p[(j%3-i%3)%3]*q[(j//3-i//3)%3]+400*(i==j) for j in states] for i in states]
    def step(x):
        return [sum(v*w for v,w in zip(row,x)) for row in b]
    vec=[1]*8
    for _ in range(320):
        vec=step(vec)
    ratio=[Q(a,400*b)-1 for a,b in zip(step(vec),vec)]
    return I(min(ratio),max(ratio))


def palette_certificate():
    out={}
    for k,palette in PALETTES.items():
        pairs=[perron_pair(p,q) for p,q in combinations(palette,2)]
        worst=I(max(v.lo for v in pairs),max(v.hi for v in pairs))
        check(worst.hi<Q('.87753'),'strict improvement over common bound')
        out[str(k)]=dict(weights=palette,denominator=20,pairs=len(pairs),worst=worst.outward(11))
    return out


if __name__=='__main__':
    print(json.dumps(dict(local=curvature_certificate(),clock=clock_certificate(),
                          rational_palettes=palette_certificate()),sort_keys=True,indent=2))

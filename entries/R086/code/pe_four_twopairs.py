"""Outward rational checks for the two-pair construction.

Run python -I -B pe_four_twopairs.py. No floating point inputs or dependencies.
The script checks the numerical assertions. The proof of the martingale
obstruction and the exact separable measurement are in the manuscript.
"""
from fractions import Fraction as F
from itertools import combinations
from math import isqrt

SCALE = 10**20


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def up(n, d):
    return -(-n // d)


class I:
    """Closed interval with endpoints in multiples of 1/SCALE."""
    __slots__ = ('lo', 'hi')

    def __init__(self, value, high=None):
        if high is not None:
            self.lo, self.hi = value, high
        elif isinstance(value, I):
            self.lo, self.hi = value.lo, value.hi
        else:
            check(isinstance(value, (int, str, F)), 'exact input required')
            x = F(value) * SCALE
            self.lo = x.numerator // x.denominator
            self.hi = up(x.numerator, x.denominator)
        check(self.lo <= self.hi, 'reversed interval')

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, other):
        y = I(other)
        return I(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-I(other))

    def __rsub__(self, other):
        return I(other) - self

    def __mul__(self, other):
        y = I(other)
        values = [a*b for a in (self.lo, self.hi) for b in (y.lo, y.hi)]
        return I(min(values)//SCALE, up(max(values), SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = I(other)
        check(y.lo > 0, 'nonpositive denominator')
        return self * I(SCALE**2 // y.hi, up(SCALE**2, y.lo))

    def __rtruediv__(self, other):
        return I(other) / self

    def __repr__(self):
        def fmt(n):
            return ('-' if n < 0 else '') + f'{abs(n)//SCALE}.{abs(n)%SCALE:020d}'
        return '[' + fmt(self.lo) + ', ' + fmt(self.hi) + ']'


def root(x):
    check(x.lo >= 0, 'negative radicand')
    return I(isqrt(x.lo*SCALE), isqrt(x.hi*SCALE) + 1)


def abs_lower(x):
    return max(x.lo, -x.hi, 0)


def vec(*a):
    return tuple(map(I, a))


def plus(a, b):
    return tuple(x+y for x, y in zip(a, b))


def minus(a, b):
    return tuple(x-y for x, y in zip(a, b))


def scale(k, v):
    return tuple(k*x for x in v)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return y*w-z*v, z*u-x*w, x*v-y*u


def unit(x):
    return scale(1/root(dot(x, x)), x)


def between(x, low, high):
    return I(low).hi < x.lo and x.hi < I(high).lo


def positive(x, lower='0'):
    return x.lo > I(lower).hi


x1, x2, h1, h2 = vec('.8477', '.7477', '.575', '.5797')
b1, b2 = root(1-h1*h1), root(1-h2*h2)
axes = (vec(b1,0,h1), vec(-b1,0,h1), vec(0,b2,-h2), vec(0,-b2,-h2))
X = (x1, x1, x2, x2)
q = [(root(x),) + scale(root(1-x), n) for x, n in zip(X, axes)]
ci = [2*x-1 for x in X]
si = [root(1-z*z) for z in ci]
W = h2*si[2] / (h1*si[0] + h2*si[2])
w0 = (W/2, W/2, (1-W)/2, (1-W)/2)
a = W*x1 + (1-W)*x2
c = 2*a-1
s = root(1-c*c)
L = [1+(1-c*z)/s for z in ci]
S = 1/sum(1/z for z in L)
p = [S/z for z in L]
ell = [(c-z)/(1-c*z) for z in ci]
m = [s*y/(1-c*z) for z,y in zip(ci,si)]


def check_data():
    print('W, a, S, p1, p3', W, a, S, p[0], p[2])
    check(between(W,'.54927986','.54927988'), 'W')
    check(between(S,'.45007982','.45007984'), 'SEP value')
    check(between(p[0],'.26053966','.26053968'), 'p1')
    check(between(p[2],'.23946032','.23946034'), 'p3')
    for i,j,k in combinations(range(4),3):
        check(abs_lower(dot(axes[i],cross(axes[j],axes[k]))) > 0, 'dependent axes')
    # Consistency checks on the signed circle formulas.
    for i in range(4):
        check(positive(m[i]), 'orientation')
        z = ell[i]*ell[i]+m[i]*m[i]
        check(z.lo <= SCALE <= z.hi, 'unit endpoints')
    beta1 = W*(1-c*ci[0])/(s*s)
    beta2 = (1-W)*(1-c*ci[2])/(s*s)
    u = h1*h1*(1-h2*h2)/(1-h1*h1*h2*h2)
    v = h2*h2*(1-h1*h1)/(1-h1*h1*h2*h2)
    for z in (u,v,1-u-v,beta1,beta2):
        check(between(z,0,1),'measurement probability')
    for z in (beta1+beta2-1, beta1*ell[0]+beta2*ell[2],
              beta1*m[0]*h1-beta2*m[2]*h2, h1*h1*(1-v)-u, h2*h2*(1-u)-v):
        check(z.lo<=0<=z.hi,'measurement identity')


def check_one_way():
    T = I('.44122')
    for z in p:
        check(between(T/z-1,0,1),'tangent domain')
    diag = [dot(w0, [v[j]*v[j] for v in q]) for j in range(4)]
    # Off-diagonals vanish identically by the equation defining W.
    smallest = I(min(y.lo for y in diag), min(y.hi for y in diag))
    check(positive(smallest,'.05599'), 'minimum eigenvalue at center')
    print('Center minimum eigenvalue', smallest)
    faces = [
        (1,I('.38693'),vec('.985382','.142099',0,'-.093970'),'.000044','.01189'),
        (3,I('.70082'),vec('.988190',0,'.129165','.082443'),'.000053','.01648')
    ]
    for omit,t,v,vertex_min,center_min in faces:
        d = T*(t/p[0]+(1-t)/p[2])-1
        rad = root(1-d*d)
        H = (1+rad)/2
        slope = -d*T*(1/p[0]-1/p[2])/(2*rad)
        residual = []
        for i,u in enumerate(q):
            y = dot(u,v)
            e = y*y/dot(v,v)-H-slope*((1 if i<2 else 0)-t)
            residual.append(e)
            if i!=omit:
                check(positive(e,vertex_min), ('face vertex',omit+1,i+1))
        center = dot(w0,residual)+smallest
        check(positive(center,center_min), ('center',omit+1))
        print('Omitted vertex',omit+1,'residuals',residual,'center',center)
    check(positive(S-T,'.00885982'),'gap')


def segments(sign):
    result = []
    for i,j in combinations(range(4),2):
        z = unit(cross(axes[i],axes[j]))
        for side in (-1,1):
            u = scale(side,z)
            def endpoint(k):
                return plus(scale(ell[k],u),scale(sign*m[k],cross(u,axes[k])))
            result.append((endpoint(i),endpoint(j)))
    return result


def check_segments(sign):
    lines = segments(sign)
    skew = separated = 0
    for (a,b),(u,v) in combinations(lines,2):
        volume = dot(minus(a,u),cross(minus(b,a),minus(v,u)))
        if abs_lower(volume)>I('.09835').hi:
            skew += 1
            continue
        # Each coordinate of the entire segment lies in the interval hull
        # of that coordinate at its endpoints.
        gaps = []
        for i in range(3):
            gaps.append(min(a[i].lo,b[i].lo)-max(u[i].hi,v[i].hi))
            gaps.append(min(u[i].lo,v[i].lo)-max(a[i].hi,b[i].hi))
        check(max(gaps)>I('.57793').hi,'segment pair not certified')
        separated += 1
    check((len(lines),skew,separated)==(12,52,14),'coverage')
    print('Orientation',sign,'segments',len(lines),'skew',skew,'box separation',separated)


def check_uniform():
    def polynomial(t):
        return 4+68*t-85*t*t-68*t*t*t
    lo,hi=vec('.59541745','.59541746')
    check(positive(polynomial(lo)) and positive(-polynomial(hi)), 'uniform optimizer')
    x=I(lo.lo,hi.hi)
    y=(8*x+1)/9
    gap=(root(1-x*x)-root(1-y*y))/4
    check(gap.hi<I('.008838').lo, 'uniform bound')
    print('Uniform bound',gap)


if __name__=='__main__':
    check_data()
    check_one_way()
    check_segments(1)
    check_segments(-1)
    check_uniform()
    print('All interval checks passed.')

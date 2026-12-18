"""Exact global certificate for all ternary doubly stochastic pair schedules.

Run with Python 3.8+ (no third-party dependencies). All proof comparisons use
fractions or integers. Decimal Newton iteration proposes rational witnesses.
"""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product
from math import comb, gcd
import json


class Poly(dict):
    """Sparse polynomials in (c,t,u), coefficient ring Z or Q."""
    @staticmethod
    def lift(other):
        return other if isinstance(other, Poly) else Poly({(0, 0, 0): other})

    def __add__(self, other):
        result = Poly(self)
        for exponent, coefficient in self.lift(other).items():
            result[exponent] = result.get(exponent, 0) + coefficient
        return Poly({e: a for e, a in result.items() if a})

    __radd__ = __add__

    def __neg__(self):
        return Poly({e: -a for e, a in self.items()})

    def __sub__(self, other):
        return self + (-self.lift(other))

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        result = Poly()
        for a, x in self.items():
            for b, y in self.lift(other).items():
                e = tuple(i + j for i, j in zip(a, b))
                result[e] = result.get(e, 0) + x*y
        return Poly({e: a for e, a in result.items() if a})

    __rmul__ = __mul__

    def diff(self, axis):
        out = Poly()
        for e, a in self.items():
            if e[axis]:
                k = list(e)
                k[axis] -= 1
                out[tuple(k)] = a*e[axis]
        return out

    def at(self, point):
        powers = [[x**i if i else 1 for i in range(1+max(e[d] for e in self))]
                  for d, x in enumerate(point)]
        return sum(a*powers[0][i]*powers[1][j]*powers[2][k]
                   for (i, j, k), a in self.items())


C, T, U = [Poly({e: 1}) for e in [(1,0,0),(0,1,0),(0,0,1)]]
A = (C-T)*(C-T)+U
D = (C-T*T+U)*(C-T*T+U)+4*T*T*U
E = C-T*T-U
H = -A*D*E + (1-C)*(4*(C-T)*D*E + 2*(C-T*T+U)*A*E + 2*A*D)
HC, HT, HU = [H.diff(d) for d in range(3)]
HTT, HTU, HUU = HT.diff(1), HT.diff(2), HU.diff(2)
LOCAL = (F('-.2175'), F('-.2165'), F('.166'), F('.1673'))
# The circulation probabilities are positive throughout this rectangle.
C_LOW, C_HIGH = F('.87753'), F('.87754')


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def basis(degree, low, high):
    """Bernstein coordinates of all monomials on a closed interval."""
    return [[sum(F(comb(i,k)*comb(j,k),comb(degree,k))*low**(i-k)*(high-low)**k
                 for k in range(min(i,j)+1)) for i in range(degree+1)]
            for j in range(degree+1)]


def controls(p, intervals):
    """Exact tensor Bernstein coefficients on the given 3-dimensional box."""
    coeff = dict(p)
    for axis,(low, high) in enumerate(intervals):
        degree = max(e[axis] for e in coeff)
        # An interval consisting of a single point evaluates and drops its degree.
        mat = [[low**i for i in range(degree+1)]] if low == high else basis(degree,low,high)
        nxt = {}
        for exp, val in coeff.items():
            for j, row in enumerate(mat):
                k = list(exp)
                k[axis] = j
                k = tuple(k)
                nxt[k] = nxt.get(k, 0) + val*row[exp[axis]]
        coeff = nxt
    return coeff


def int_net(c, bounds):
    a,b,d,e = bounds
    coeff = controls(H, [(c,c),(a,b),(d,e)])
    scale = 1
    for x in coeff.values():
        scale = scale*x.denominator//gcd(scale,x.denominator)
    nt, nu = max(k[1] for k in coeff), max(k[2] for k in coeff)
    return tuple(tuple(int(scale*coeff.get((0,i,j), 0)) for j in range(nu+1))
                 for i in range(nt+1))


def split_line(line):
    """Both midpoint Bernstein restrictions, scaled by the same 2**degree."""
    left, right = [], []
    current = line
    for level in range(len(line)):
        shift = len(line)-1-level
        left.append(current[0] << shift)
        right.append(current[-1] << shift)
        current = [a+b for a,b in zip(current,current[1:])]
    return tuple(left),tuple(reversed(right))


def split(net, axis):
    lines = list(zip(*net)) if axis == 0 else net
    pairs = [split_line(line) for line in lines]
    halves = [tuple(pair[side] for pair in pairs) for side in (0,1)]
    return [tuple(zip(*half)) for half in halves] if axis == 0 else halves


def outside(c):
    """Exclude every feasible circulant outside LOCAL, including u=0."""
    initial = (F(-1,2), (3*c-1)/2, F(0), F(3,4))
    stack = [(initial,int_net(c,initial),0)]
    counts = dict(positive=0, local=0, infeasible=0, radius=0, splits=0, depth=0)
    ta,tb,ua,ub = LOCAL
    while stack:
        box, net, depth = stack.pop()
        a,b,d,e = box
        counts['depth'] = max(counts['depth'],depth)
        check(depth < 160, 'global subdivision did not certify a box')
        if d > (1-a)**2/3:
            counts['infeasible'] += 1
        elif min(a*a,b*b,0 if a <= 0 <= b else max(a*a,b*b))+d >= c:
            counts['radius'] += 1
        elif ta <= a and b <= tb and ua <= d and e <= ub:
            counts['local'] += 1
        elif min(map(min, net)) > 0:
            counts['positive'] += 1
        else:
            counts['splits'] += 1
            axis = 0 if b-a >= e-d else 1
            m = (a+b)/2 if axis == 0 else (d+e)/2
            boxes = [(a,m,d,e),(m,b,d,e)] if axis == 0 else [(a,b,d,m),(a,b,m,e)]
            stack.extend((bx, child, depth+1) for bx,child in zip(boxes,split(net,axis)))
    return counts


def newton_proposal():
    """Untrusted starting point generation. All returned digits are checked below."""
    with localcontext() as ctx:
        ctx.prec = 65
        x = list(map(Decimal, ['.87753559','-.21695','.16666']))
        polys = [H, HT, HU]
        jac = [[p.diff(i) for i in range(3)] for p in polys]
        for _ in range(7):
            mat = [[p.at(x) for p in row]+[-poly.at(x)] for row,poly in zip(jac,polys)]
            for i in range(3):
                pivot = max(range(i,3),key=lambda j: abs(mat[j][i]))
                mat[i],mat[pivot] = mat[pivot],mat[i]
                mat[i] = [v/mat[i][i] for v in mat[i]]
                for j in range(3):
                    if j != i:
                        factor = mat[j][i]
                        mat[j] = [z-factor*y for z,y in zip(mat[j],mat[i])]
            x = [v+row[-1] for v,row in zip(x,mat)]
        return tuple(F(v.quantize(Decimal('1e-36'))) for v in x)


def exact_range(p, low, high, bounds):
    a,b,d,e = bounds
    values = controls(p,[(low,high),(a,b),(d,e)]).values()
    return min(values),max(values)


def check_local():
    ta,tb,ua,ub = LOCAL
    check(0 < ua < ub < (1-tb)**2/3 and F(-1,2) < ta < tb < 0,'interior')
    check(C_LOW-ta*ta-ub>0 and (C_LOW-tb)**2>ub
          and (C_LOW-ta*ta+ua)**2>4*ta*ta*ub,'largest-root branch')
    tt = exact_range(HTT,C_LOW,C_HIGH,LOCAL)
    tu = exact_range(HTU,C_LOW,C_HIGH,LOCAL)
    uu = exact_range(HUU,C_LOW,C_HIGH,LOCAL)
    dc = exact_range(HC,C_LOW,C_HIGH,LOCAL)
    mu = F(1,2)
    off = max(abs(x) for x in tu)
    check(tt[0]>mu and uu[0]>mu and (tt[0]-mu)*(uu[0]-mu)>off*off,'strong convexity')
    check(dc[1]<-1, 'strict decrease')
    check(exact_range(H,C_LOW,C_LOW,LOCAL)[0]>0, 'lower end of local branch')
    return mu,dict(Htt=[float(x) for x in tt],Htu=[float(x) for x in tu],
                   Huu=[float(x) for x in uu],Hc=[float(x) for x in dc])


def decimal_text(v, places):
    """Exact finite decimal for rationals whose scaled value is integral."""
    n = v*10**places
    check(n.denominator == 1,'terminating decimal')
    s = str(abs(int(n))).zfill(places+1)
    return ('-' if n<0 else '')+s[:-places]+'.'+s[-places:]


def log_coefficient(c, terms=20):
    """Rational enclosure of 1/(-log c) by the atanh series."""
    y=(1-c)/(1+c)
    lower=2*sum(y**(2*j+1)/(2*j+1) for j in range(terms))
    tail=2*y**(2*terms+1)/((2*terms+1)*(1-y*y))
    return 1/(lower+tail),1/lower


def verified():
    c0,t0,u0 = newton_proposal()
    radius = F(1,10**32)
    low,high = c0-radius,c0+radius
    ta,tb,ua,ub = LOCAL
    check(C_LOW<low<high<C_HIGH and ta<t0<tb and ua<u0<ub,'proposal within proof region')
    mu, local_bounds = check_local()
    check(H.at((high,t0,u0)) < 0,'strict feasible upper bound')
    report = outside(high)
    g1,g2 = HT.at((low,t0,u0)), HU.at((low,t0,u0))
    check(H.at((low,t0,u0))-(g1*g1+g2*g2)/(2*mu)>0,'global lower support')
    # A minimum lies in the interior since H(high)>0 on the boundary:
    # for boundary points certify the four sides independently as well.
    sides = [(ta,ta,ua,ub),(tb,tb,ua,ub),(ta,tb,ua,ua),(ta,tb,ub,ub)]
    side_pieces=0
    todo=[(side,0) for side in sides]
    while todo:
        side,depth=todo.pop()
        if exact_range(H,high,high,side)[0]>0:
            side_pieces+=1
            continue
        check(depth<20,'interior minimum')
        a,b,d,e=side
        if a==b:
            m=(d+e)/2
            halves=[(a,b,d,m),(a,b,m,e)]
        else:
            m=(a+b)/2
            halves=[(a,m,d,e),(m,b,d,e)]
        todo.extend((half,depth+1) for half in halves)
    report['positive_boundary_pieces']=side_pieces
    # Strong convexity bounds displacement by the residual gradient over the c bracket.
    gx = exact_range(HT,low,high,(t0,t0,u0,u0))
    gy = exact_range(HU,low,high,(t0,t0,u0,u0))
    error_tu = F(1,10**29)
    check(max(map(abs,gx))**2+max(map(abs,gy))**2<(mu*error_tu)**2,'parameter enclosure')
    check(F('-.2169465573371')<t0-error_tu<t0+error_tu<F('-.2169465573370')
          and F('.1666588670517')<u0-error_tu<u0+error_tu<F('.1666588670518'),
          'independent transfer input enclosure')
    scale=10**17
    gl=log_coefficient(low)[0]*scale
    gh=log_coefficient(high)[1]*scale
    gamma=[decimal_text(F(gl.numerator//gl.denominator,scale),17),
           decimal_text(F(-((-gh.numerator)//gh.denominator),scale),17)]
    return dict(c_interval=[decimal_text(v,36) for v in (low,high)],
                t_interval=[decimal_text(v,36) for v in (t0-error_tu,t0+error_tu)],
                u_interval=[decimal_text(v,36) for v in (u0-error_tu,u0+error_tu)],
                coefficient_interval=gamma, subdivision=report, strong_convexity='1/2',
                display_only_local_bounds=local_bounds)


if __name__ == '__main__':
    print(json.dumps(verified(),indent=2,sort_keys=True))

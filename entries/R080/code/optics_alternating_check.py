"""Finite exact checks for the signed-power formulas, with no external packages.

Run python -B optics_alternating_check.py. These tests exercise the polynomial
reduction, formal branch and reversion, and the Gaussian norm identity.
They do not prove any asymptotic estimate or certify optimality.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb, factorial, prod


def require(condition, label, *args):
    if not condition:
        raise AssertionError((label, args))


def generalized_binomial(n, h):
    if h < 0:
        return 0
    return prod(n - j for j in range(h)) // factorial(h)


@cache
def g_power(P, h, j):
    # Lagrange inversion for G=1-w G^(P+1), including negative h.
    if j == 0:
        return Q(1)
    value = (-1)**j * Q(h, j) * generalized_binomial((P+1)*j+h-1, j-1)
    require(value.denominator == 1, "integrality", P, h, j)
    require(abs(value) <= 2**abs(h)*4**(P*j), "Cauchy bound", P, h, j)
    return value


def mul(p, q):
    return [sum(p[k]*q[j-k] for k in range(j+1)) for j in range(len(p))]


def check_branch():
    count = 0
    for P in range(2, 17):
        order = 18
        g = [g_power(P, 1, h) for h in range(order)]
        one = [1] + [0]*(order-1)
        r = one
        for h in range(1, 43):
            r = mul(r, g)
            require(r == [g_power(P, h, j) for j in range(order)], "positive power", P, h)
            inv_r = [g_power(P, -h, j) for j in range(order)]
            require(mul(r, inv_r) == one, "negative power", P, h)
            if h == P+1:
                require(g[1:] == [-x for x in r[:-1]], "implicit equation", P)
            count += 2
    return count


@cache
def reduce_monomial(P, k, s):
    # Return terms (i,b,h,q,c) for c a^q u^i v^b t^h on t(u^P+v^P)=a.
    # Leave v^P in the basis and always replace u^P.
    if k and s:
        l = min(k, s)
        return tuple((i,b,h+l,q,c) for i,b,h,q,c in reduce_monomial(P,k-l,s-l))
    if k < P and s <= P:
        return ((k,s,0,0,1),)
    lower = (k-P,0) if k >= P else (0,s-P)
    other = (k-P,P) if k >= P else (P,s-P)
    dd = defaultdict(int)
    for i,b,h,q,c in reduce_monomial(P, *lower):
        dd[i,b,h-1,q+1] += c
    for i,b,h,q,c in reduce_monomial(P, *other):
        dd[i,b,h,q] -= c
    return tuple((*key,c) for key,c in dd.items() if c)


def laurent_add(out, P, i,b,h,q,c, floor=0):
    # Substitute v=a u^(-P-1) G and t=a u^(-P) G.
    start = i-(P+1)*b-P*h
    step = P*(P+2)
    for j in range((start-floor)//step+1):
        key = (start-step*j, b+h+q+P*j)
        out[key] += c*g_power(P,b+h,j)


def check_reduction():
    count = 0
    for P in range(2, 11):
        for k in range(41):
            for s in range(9):
                D = k+s
                # A rational point on the same algebraic curve. The formal
                # identities do not require the two inputs to be conjugates.
                u, v = Q(1), Q(3,5)
                t = u*v
                a = t*(u**P+v**P)
                vals = reduce_monomial(P,k,s)
                rhs = Q(0)
                difference = defaultdict(Q)
                laurent_add(difference,P,k,s,0,0,1,-8)
                for i,b,h,q,c in vals:
                    require(0 <= i < P and 0 <= b <= P and not (i and b),
                            "normal form", P,k,s,i,b)
                    require(-D <= h <= D, "degree", P,k,s,h)
                    rhs += c*a**q*u**i*v**b*t**h
                    laurent_add(difference,P,i,b,h,q,-c,-8)
                require(rhs == u**k*v**s, "curve evaluation", P,k,s)
                require(all(x == 0 for x in difference.values()), "branch reduction", P,k,s)
                count += 2
    return count


def check_reversion():
    count = 0
    for P in range(2, 15):
        for s in range(13):
            for k in (0, 2*P, 10*P*P):
                for l in range(8):
                    # For F=u^k v^s the only candidate v-degree after
                    # reversion is m=s+P l. Sum all paths contributing to it.
                    m = s+P*l
                    total = Q(0)
                    for i in range(l+1):
                        j = s+P*i
                        h = l-i
                        if j < h:
                            continue
                        b = k-P*l
                        # Direct expansion of u^k v_a(u)^s followed by
                        # (u^(P+1) v+u v^(P+1))^j.
                        left = k-(P+1)*s-P*(P+2)*i
                        right = left+(P+1)*j-P*h
                        require(right == b and j+P*h == m, "reversion index", P,k,s,l,i)
                        total += comb(j,h)*g_power(P,s,i)
                    require(total == int(l == 0), "reversion coefficient", P,k,s,l)
                    count += 1
    return count


def compositions(d,t):
    if d == 1:
        yield (t,)
        return
    for i in range(t+1):
        for tail in compositions(d-1,t-i):
            yield (i,)+tail


def multi_factorial(v):
    return prod(factorial(i) for i in v)


def check_gaussian():
    count = 0
    for d,b,m in product(range(1,4),range(6),range(4)):
        # Deterministic integer coefficients in the unnormalized monomial basis.
        terms = {}
        for s,k in product(compositions(d,m),compositions(d,b)):
            terms[s,k] = sum((i+1)*(s[i]+2*k[i]) for i in range(d)) % 7-3
        top = sum(c*c*multi_factorial(s)*multi_factorial(k)
                  for (s,k),c in terms.items())
        moment = 0
        for (s,k),c in terms.items():
            for (u,v),a in terms.items():
                z = tuple(s[i]+v[i] for i in range(d))
                if all(z[i] == k[i]+u[i] for i in range(d)):
                    moment += c*a*multi_factorial(z)
        require(moment >= top, "complex Gaussian moment", d,b,m)
        count += 1
    return count



def zadd(u,v):
    return u[0]+v[0], u[1]+v[1]


def zmul(u,v):
    return u[0]*v[0]-u[1]*v[1], u[0]*v[1]+u[1]*v[0]


def zpow(u,j):
    if j < 0:
        t = u[0]**2 + u[1]**2
        return zpow((u[0]/t,-u[1]/t),-j)
    a = (Q(1),Q(0))
    for _ in range(j):
        a = zmul(a,u)
    return a


def check_physical_angles():
    # For P=2,4 all roots of unity are Gaussian rationals. Choose one
    # rational point on each curve with t in [1,2] and a in [1/2,1].
    # Multiplying the Fourier weights by t^(-i/2) gives u^(-i)/P.
    count = 0
    for P,root in ((2,(-1,0)), (4,(0,1))):
        for y in (Q(j,100) for j in range(1,100)):
            t = 1+y*y
            a = 2*t*zpow((Q(1),y),P)[0]
            if Q(1,2) <= a <= 1:
                break
        require(1 <= t <= 2 and Q(1,2) <= a <= 1, "physical parameters",P)
        for sign in (1,-1):
            base = (Q(1),sign*y)
            angles = [zmul(base,zpow(root,j)) for j in range(P)]
            vP = zpow((base[0],-base[1]),P)
            require(vP[1] != 0, "angular independence",P)
            require(all((u[0],-u[1]) in [zmul((Q(1),-sign*y),zpow(root,j))
                                         for j in range(P)] for u in angles),
                    "conjugation symmetry",P)
            for s,k,i in product(range(6),range(13),range(P)):
                physical = (Q(0),Q(0))
                for u in angles:
                    # The physical input is v=conj(u), not u. The
                    # renormalized entry (s,k) is v^s * conj(v)^k
                    # after removing the common factorial prefactor.
                    v = u[0],-u[1]
                    entry = zmul(zpow(v,s),zpow((v[0],-v[1]),k))
                    physical = zadd(physical,zmul(zpow(u,-i),entry))
                physical = zmul(physical,(Q(1,P),0))
                predicted = (Q(0),Q(0))
                for h,b,p,q,c in reduce_monomial(P,k,s):
                    if h==i and b==0:
                        predicted = zadd(predicted,(c*t**p*a**q,0))
                    if b==P-i and h==0:
                        predicted = zadd(predicted,zmul(vP,(c*t**(p-i)*a**q,0)))
                require(physical == predicted,"physical Fourier coefficient", P,sign,s,k,i)
                count += 1
    return count


if __name__ == "__main__":
    print("Implicit series and signed powers", check_branch())
    print("Algebraic and Laurent reductions", check_reduction())
    print("Reversion coefficient identities", check_reversion())
    print("Multimode complex Gaussian moments", check_gaussian())
    print("Physical phase, conjugation and angular projection", check_physical_angles())

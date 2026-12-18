"""Independent audit of the two-band data. Standard library only.
Read ONLY the integer arrays, not the verification code or its output.
Instead of the primary method, divide all integrals by phi(0), propagate
the scaled normalized Hermite recurrence from degree zero, and test the
squared norm directly with a common denominator. This also checks the
alternative probabilities 1237/4000 and 2763/4000.
"""
from pathlib import Path
from math import isqrt
from fractions import Fraction as F
import ast,json
if not __debug__:raise RuntimeError("Run with assertions enabled")
source=Path(__file__).with_name('optics_analytic_pair.py').read_text(encoding='utf-8-sig')
tables={s.targets[0].id:ast.literal_eval(s.value) for s in ast.parse(source).body
        if isinstance(s,ast.Assign) and isinstance(s.targets[0],ast.Name)
        and s.targets[0].id in ('FIRST','SECOND')}
N=238000
D=10**60
# Sqrt(pi/2) enclosed with rational square roots and Machin's identity
def atan(q,j):
    return sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(j+1))
def root(a):
    return F(isqrt(a.numerator*D**2//a.denominator),D)
L=root(8*atan(5,55)-2*atan(239,54))
U=root(8*atan(5,54)-2*atan(239,55))+F(1,D)
def ceil(x):
    return -(-x.numerator//x.denominator)
def values(j):
    x=F(j,1000)
    assert 0<x<8
    # exp(+x*x/4) by a positive series with a geometric remainder,
    # integral 0..x of exp(-u*u/2) by the signed Taylor remainder
    v=x*x/4
    a=s=F(1)
    b=t=x
    for i in range(1,221):
        a*=v/i
        b*=-2*v/i
        s+=a
        t+=b/(2*i+1)
    assert t<L
    r=s+2*a*v/221
    y=D//r
    assert D/s-y<2
    return y,s*(L-t),r*(U-t+b/441)

# T_j/D approximates exp(-x^2/4)*He_j(x)/sqrt(j!).
# The local error is at most 201/D since |T|<=100D throughout.
# At steps 0..16 use the row-sum bound 9. After that use the form
# Q_j = z_j^2 + z_(j-1)^2 - x z_j z_(j-1)/sqrt(j).
# The eigenvalues are 1 +/- |x|/(2 sqrt(j)). At j >= 16 they are
# between 1/70 and 2. Completing a square gives
# Q_j >= (1-x^2/(4j)) z_j^2. The exact update satisfies
# (j+1) Q_(j+1) = j Q_j + z_j^2. Its ratio is bounded by
# 1 + x^2/((4j-x^2)(j+1)), below 4 at 16 and at most
# 1 + 1/(j-16) thereafter (x^2 < 64). The telescoping product
# on every subinterval is <= 4(N+1), so the Euclidean transfer
# norm is bounded by sqrt(70*2*4*(N+1)) < 24 sqrt(N+1).
bound = F(max(abs(x) for data in tables.values() for x, _ in data), 1000)
assert bound == F(7885, 1000) and 1-bound/8 >= F(1,70)
assert 1+bound**2/((64-bound**2)*17) < 4 and 70*2*4 < 24**2
err=D//10**28
assert 24*(isqrt(N+1)+1)*(2*9**17+N)*201<err





def columns(name,minimum):
    rows=tables[name]
    assert len(rows)==58 and min(j for j,c in rows)==minimum
    X=[j*(D//1000) for j,c in rows]
    K=[c for j,c in rows]  # common overall scaling cancels
    mass=sum(map(abs,K))
    A=[]
    mean=F(0)
    for j,c in rows:
        y,l,u=values(j)
        A.append(y)
        mean+=min(c*l,c*u)
    m=(D*mean)//1
    assert m>0
    # tail norm <= .929 via |H|^2 <= sqrt(n)/(n-17)
    n=N+1
    assert (1000*mass*D)**2 < (929*m)**2*isqrt(n)*(n-17)
    prev=[0]*len(K)
    r=0
    for n in range(1,N+1):
        assert max(map(abs,A))<=100*D
        value=abs(sum(x*y for x,y in zip(K,A)))+mass*err
        yield value,m
        if n==N:break
        q=isqrt(n*D*D)
        prev,A=A,[(x*t-r*z)//q for x,t,z in zip(X,A,prev)]
        r=q

# Test all positive degrees. No division by approximated roots in scores.
ps=[(31,100),(1237,4000)]
tops=[0,0]
for n,((a,b),(c,d)) in enumerate(zip(columns('FIRST',1100),columns('SECOND',1405)),1):
    v=(a*d)**2
    w=(b*c)**2
    unit=n*(b*d)**2
    for j,(p,q) in enumerate(ps):
        val=(p*v+(q-p)*w)*10**12
        tops[j]=max(tops[j],(val+unit*q-1)//(unit*q))
assert n==N and tops[0]<998887000000 and max(tops)<10**12
assert F(1237*1100+2763*1405,4000*1000)==F('1.31067875')
print(json.dumps(dict(status='pass',degree=n,tail_norm_upper='0.929',
                      squared_norm_ceiling_1e12=tops,weights=ps,threshold='1.31067875')))

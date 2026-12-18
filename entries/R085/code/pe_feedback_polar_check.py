"""Exact, reproducible bounds on the gain from feedback for a nonuniform ensemble.
Pure Python. No external files or floating-point operations. Use Python 3.11+.
"""
from fractions import Fraction as F
from math import isqrt
import json
if not __debug__:
    raise RuntimeError('Enable assertions')
S=10**12
p0,p=F(5657,20000),F(4781,20000)
c0,c=F(2147,2500),F(276,625)
d,h,t=F(7,25),F(24,25),F(67,100)
T=F(448059,10**6)
P=(p0,p,p,p)
assert p0+3*p==1 and T>max(P) and d*d+h*h==1

def sqrt_floor(x):
    lo=F(isqrt(x.numerator*S*S//x.denominator),S)
    assert lo*lo<=x<(lo+F(1,S))**2
    return lo

# The two-message protocol. All operations here are on fractions.
s0,s=sqrt_floor(1-c0*c0),sqrt_floor(1-c*c)
r0,r1=sqrt_floor(1+t*t),sqrt_floor(1+d*d*t*t)
# Exact success has numerator
# d p0 (sqrt(1+t^2)+s0+t*c0) + p (sqrt(1+d^2 t^2)+s-d*t*c).
# The denominator is d sqrt(1+t^2) + sqrt(1+d^2 t^2).
bot=d*r0+r1
top=d*p0*(r0+s0+t*c0)+p*(r1+s-d*t*c)
lower=top/(bot+(1+d)/S)
upper=(top+2*(d*p0+p)/S)/bot
assert lower>F(45727452,10**8) and upper<F(45727453,10**8)
assert lower-T>F(921552,10**8)

# Each coordinate and rotation sine is accurate to 1/S. Every axis
# coordinate has magnitude <=1. Rodrigues entries therefore have error
# <=4/S. Multiplying by p_i<=1 and rounding down costs <1/S more.
# Store the nine entries of S times an approximation to p_i R_i.
z=sqrt_floor(F(3))
axes=[(0,0,1),(h,0,-d),(-h/2,h*z/2,-d),(-h/2,-h*z/2,-d)]
def approx(i):
    a=axes[i]
    x,y,w=a
    J=(0,-w,y,w,0,-x,-y,x,0)
    C,B=(c0,s0) if i==0 else (c,s)
    assert max(map(abs,a))<=1
    return tuple((S*P[i]*(C*(j==k)+(1-C)*a[j]*a[k]+B*J[3*j+k]))//1
                 for j in range(3) for k in range(3))
M=[approx(i) for i in range(4)]
# The spectral error is <=15/S. For any convex combination the error
# of M^T M at unit scale is <=(2+15/S)*15/S < 31/S.
assert (2+F(15,S))*15<31
def coef(i,j):
    a,b=M[i],M[j]
    def mul(u,v):
        return sum(a[u+3*k]*b[v+3*k] for k in range(3))
    offset=2*S*S*(T*T-T*(P[i]+P[j])-F(31,S))
    assert offset.denominator==1
    return tuple(mul(u,v)+mul(v,u)+(int(offset) if u==v else 0)
                 for u,v in ((0,0),(1,1),(2,2),(0,1),(0,2),(1,2)))

def positive(m):
    a,b,c,d,e,f=m
    return a>0 and a*b>d*d and a*b*c+2*d*e*f-a*f*f-b*e*e-c*d*d>0

counts={}
def visit(Q,depth=0):
    # Q contains the exact polarized quadratic matrices, in units
    # 1/(2*S*S*4^depth), at the vertices of the current tetrahedron.
    assert depth<70
    worst=-1
    edge=None
    for i in range(4):
        assert positive(Q[i][i]),('diagonal',depth,i)
        for j in range(i):
            if positive(Q[i][j]):
                continue
            length=sum(Q[i][i][u]+Q[j][j][u]-2*Q[i][j][u] for u in range(3))
            assert length>=0
            if length>worst:
                worst=length
                edge=(i,j)
    if edge is None:
        counts[depth]=counts.get(depth,0)+1
        return
    i,j=edge
    # Replace vertex i, then vertex j, by their midpoint. The union
    # of the resulting two closed tetrahedra is the parent.
    adj=[tuple(2*(x+y) for x,y in zip(Q[i][k],Q[j][k])) for k in range(4)]
    mid=tuple((x+y)//2 for x,y in zip(adj[i],adj[j]))
    def child(u,v,victim):
        if u==v==victim:return mid
        if u==victim:return adj[v]
        if v==victim:return adj[u]
        return tuple(4*x for x in Q[u][v])
    for victim in edge:
        visit([[child(u,v,victim) for u in range(4)] for v in range(4)],depth+1)
visit([[coef(i,j) for j in range(4)] for i in range(4)])
print(json.dumps(dict(status="pass",one_way_upper=str(T),two_message_lower="0.45727452",
     two_message_upper="0.45727453",gap_lower="0.00921552",leaf_count=sum(counts.values()),
     depth=max(counts),leaf_histogram=counts),indent=2))

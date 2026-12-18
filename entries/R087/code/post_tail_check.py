"""Exact rational regression for the four-target posterior problem. Python 3.10+."""
from fractions import Fraction as Q
from itertools import product
from json import dumps

def check(a, horizon):
    q = (1-a)/(1+a)
    K = (-1, -a, Q(0), a, 1)
    goals = {(1,a),(-a,1),(-1,-a),(a,-1)}
    grid = list(product(K, repeat=2))
    loss = {z: Q(int(z not in goals)) for z in grid}
    def in_hull(x,y):
        for _ in range(4):
            if x>a and y!=a:
                return False
            x,y = -y,x
        return True
    legal = [z for z in grid if in_hull(*z)]
    tail = {z:loss[z] for z in legal}
    def envelope(table):
        def lower(x,y):
            v=[(s,table[s,y]) for s in K if (s,y) in table]
            ret=table[x,y]
            for l,b in v:
                for u,c in v:
                    if l<x<u:
                        ret=min(ret, ((u-x)*b+(x-l)*c)/(u-l))
            return ret
        # table is cost if next speaker is Alice. Rotate to make Bob next.
        return {(x,y): lower(x,y) for x,y in table}
    def move(table):
        rotated={(x,y):table[-y,x] for x,y in table}
        return envelope(rotated)
    for m in range(horizon+1):
        f=Q(1) if m<2 else ((1-q)/2 if m==2 else q**(m-3)*min(q,1-q)/2)
        t=Q(1) if m<2 else q**(m-2)/(1+a)
        assert loss[0,0]==f and tail[0,0]==t,(a,m,loss[0,0],f,tail[0,0],t)
        if m>=2:
            g=q**(m-2)*min(q,1-q)/(1+q)
            assert loss[-a,a]==g and loss[a,a]==q*g
        if m<horizon:
            loss,tail=move(loss),move(tail)
    assert 2+1/((1+a)*(1-q))==2+1/(2*a)
    assert (1-q)-q*a==a
    for i,j in product((-1,1),repeat=2):
        assert sum(Q(1,4)*(1+i*x)*(1+j*y) for x,y in goals)==1
    return horizon+1

def potential(p, u, n):
    # q=u**(2*(p-1)) makes the scale ratio rational
    q=u**(2*(p-1))
    a=(1-q)/(1+q)
    r=1-a
    delta=min(a,r)/(8*(n+1)**2)
    d0=Q(1,8*(p-1))
    b=(1-delta/r-(p-1)*d0*u**(n-1))/(1+delta/(1+a))
    def J(t,k):
        return t**p/(t+d0*u**k)**(p-1)
    def H(x,y):
        return min(Q(1),(1-max(abs(x),abs(y)))/r)
    def F(x,y):
        s=Q(0)
        for _ in range(4):
            s+=max(0,x-a)**p*abs(y-a)**p
            x,y=-y,x
        return s
    assert 0<b<1
    pts={Q(j,8) for j in range(-8,9)}|{s*a+t*delta for s,t in product((-1,1),(-2,-1,0,1,2))}
    count=0
    for x,y in product(pts,repeat=2):
        assert -1<=x<=1 and -1<=y<=1
        if y<0:
            continue
        D=min(max(abs(x-z),abs(y-w)) for z,w in [(1,a),(-a,1),(-1,-a),(a,-1)])
        assert H(x,y)<=D/r and F(x,y)<=4*2**p*D**p
        rhs=J(min(Q(1),(1-y)/r),n) if y>=a+delta else J((1-x)/r,n)
        assert J(H(x,y),n-1)+2*delta**(-2*p)*F(x,y)>=q*b*rhs
        count+=1
    return count

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    parameters=sorted({Q(j,k) for k in range(2,16) for j in range(1,k)}|{Q(1,10000),Q(9999,10000),Q(57027489,10**8)})
    n=sum(check(a,24) for a in parameters)
    s=sum(potential(p,u,k) for p,u,k in product([2,3,5],[Q(1,2),Q(3,4),Q(9,10)],[1,2,5,12]))
    print(dumps(dict(parameters=len(parameters),max_messages=24,deadline_tests=n,
                     rational_potential_tests=s,arithmetic="Fraction",passed=True),indent=2))

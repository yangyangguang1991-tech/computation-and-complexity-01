"""Rational checks for the four-piece relaxation in the optimization proof.
The finite rational samples supplement the analytic argument. The root bounds,
endpoint comparisons and local occupation sums here are also exact.
"""
from fractions import Fraction as Q
from math import comb
from itertools import combinations
import json


def isolate(f,a,b):
    assert f(a)<0<f(b)
    for _ in range(256):
        t=(a+b)/2
        if f(t)<0:a=t
        else:b=t
    return a,b


def samples(a,b):
    for j in range(801):
        yield a+(b-a)*j/800


def check(s,t0,t1):
    # The first two intervals use t=s. Each row has mass, t, b, v^2, lambda^2.
    if s<=t0:
        m=30*s*s
        atoms=[(5/(8*s*s),s,8*s*s,16*s*s,0),(3/(8*s*s),s,0,0,0)]
        assert 4*s<=1-8*s*s/(1+s)
    elif s<=t1:
        m=(15*s*s+5*s)/(1+2*s)
        B=m+10*s*s
        n=25/B
        N=1/(s*s)
        b=B/5
        v=1-b/(1+s)
        Y=n*v*v
        R=max(0,10-Y-n)/(N-n)
        atoms=[(n,s,b,v*v,min(1,(10-Y)/n)),
               (N-n,s,0,min(1,R),max(0,R-1))]
    else:
        # Use a rational mean between the allowed roots of u(1-u)=W.
        m=2+s/(1+3*s)
        D=1-s*s
        F=s*s/(1+3*s)
        W=F/(1-s)**2
        r=max(Q(1,2),(2-10*s*s-F)/D,(1-3*s*s-F)/D)
        assert r<1 and r*(1-r)>=W and 2*D*r<=2-5*s*s-F
        H=5-D*r/(s*s)
        R=10-(2-D*r-F)/(s*s)
        assert 0<=R<=H and 1/(s*s)+H<=31
        vv=1-D*r-F
        assert 0<=vv<=1 and vv/(s*s)<=3
        X=1+vv
        TBV=D*(r-(1-s)*(r-W))/s
        B2=D*D*(r-W)/(s*s)+H
        assert X+TBV==m and B2==m+X and (1+vv)/(s*s)+R==10
        return
    assert sum(row[0] for row in atoms)<=31
    v2=t2=bb=x=tbv=b2=vl=Q(0)
    for mass,t,b,v,y in atoms:
        assert mass>=0 and 0<=b<=1-t*t and 0<=y<=1
        assert (t*b/(1-t*t))**2<=v<=(1-b/(1+t))**2
        t2+=mass*t*t
        bb+=mass*b
        b2+=mass*b*b
        v2+=mass*(v+y)
        vl+=mass*v*y
        x+=mass*t*t*(v+y)
    tbv=20*s*s if s<=t0 else 5*s*(1-b2/(5*(1+s)))
    assert [t2,bb,v2,x+tbv,b2]==[1,5,10,m,m+x] and vl<=3


def main():
    if not __debug__:raise ValueError("Enable assertions")
    minus=isolate(lambda s:12*s*s+3*s-1,Q(18,100),Q(19,100))
    zero=isolate(lambda s:45*s**3+16*s*s-6*s-2,Q(359,1000),Q(36,100))
    star=isolate(lambda s:-3*s**3+9*s*s-s-1,Q(43,100),Q(431,1000))
    count=0
    for interval in ((Q(18,100),minus[0]),(minus[1],zero[0]),(zero[1],star[0])):
        for s in samples(*interval):
            check(s,minus[0],zero[0])
            count+=1
    assert Q(18,100)**2>=Q(1,31)
    beta=[Q(1,5),Q(1,6),Q(2,9)]
    tests=0
    for k in (5,6):
        for a in range(3):
            for chosen in combinations(range(k),a):
                for z in ([None] if k==5 else range(k)):
                    value=sum(beta[len(set(I)&set(chosen))] for I in combinations(range(k),4)
                              if z is None or z in I)
                    assert value<=k-4
                    tests+=1
    gap_tests=0
    for n in range(3,201):
        d=1<<n
        lower=d/(2*star[1]**2)
        upper=d/(2*star[0]**2)
        if int(lower)==int(upper):
            assert int(lower)+1<=comb(d,2)
            gap_tests+=1
    assert gap_tests==198
    return dict(status='pass',rational_points=count,occupation_vertices=tests,
                adjacent_integer_certificates=gap_tests,
                intervals=[[str(x) for x in i] for i in (minus,zero,star)])


if __name__=='__main__':
    print(json.dumps(main(),indent=2))

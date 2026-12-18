"""Independent bound verifier using nonnegative quadratic Bernstein coefficients.
This does not compute the minimizing stationary point used by congruence_certificate."""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import json

def boxes(a,b,c,depth=0):
    if min(a,b,c)>0:return (1,depth)
    assert a>0 and c>0 and depth<20,(a,b,c,depth)
    m=(a+b+b+c)/4
    l,h=boxes(a,(a+b)/2,m,depth+1)
    r,j=boxes(m,(b+c)/2,c,depth+1)
    return l+r,max(h,j)
def test(N,k,subdivisions):
    n=2*N
    def D(i):return Q((n-k-i)**2,(n-i-i)*(n-i-i-1))
    def minimum(i):
        R=N-i
        t=2*(k-i)
        return Q(R**t-(R-1)**t,2*R**(t-1))
    def maximum(i):return Q((k-i)*(n-k-i),n-2*i)
    def maxsecond(i,u):
        m=n-2*i
        # Work with the expected ordered-pair count E[D(D-1)], D=2H.
        q=m//2-1
        v=(Q(q*q-1,q*q)**(2*(k-i)))
        pair=Q(m*(m-1),4)*(8*u/m-1+v*(1-4*u/m)**2)
        return min(Q(k-i-1,2),(pair-2*u)/(8*u))
    l=minimum(1)
    h=maximum(1)
    rho=Q(factorial(n-2),(n-2)**(k-1)*factorial(n-k-1))
    e=D(1)*D(2)*rho**2*(1-D(0)/minimum(0))
    total=depth=0
    for a in range(subdivisions):
        left=l+(h-l)*a/subdivisions
        right=l+(h-l)*(a+1)/subdivisions
        u=max(minimum(2),((n-2)*left-(n-3))/(n-4))-D(2)
        z=min(maximum(0),((n-2)*right+(n-1))/n)
        b0=maxsecond(0,z)
        b1=maxsecond(1,right)
        assert min(e,u,b0,b1)>0
        constant=left*u+e-right*b1
        linear=-b0*(u+Q(1,3))
        quadratic=Q(2,3)*b0**2
        count,deep=boxes(constant,constant+linear/2,constant+linear+quadratic)
        total+=count
        depth=max(depth,deep)
    return total,depth
def verify_tail(k):
    lower=lambda i:Q((k-i)*(161-2*k),160-2*i)
    M=lower(1)
    U=lower(2)-1
    e=(Q(159-k,158)*Q(316-(k-1)*(k-2),316))**2*(1-1/lower(0))
    b=Q(k-1,2)
    constant=M*U+e-b*(k-2)
    linear=-b*(U+Q(1,3))
    return boxes(constant,constant+linear/2,constant+linear+2*b*b/3)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled.')
    data=[]
    for d in [8,11]:
        total=depth=count=0
        for k in range(5,15):
            for N in range(k,80):
                cells,h=test(N,k,d)
                total+=cells
                depth=max(depth,h)
                count+=d
        data.append(dict(subdivisions=d,slabs=count,bernstein_boxes=total,depth=depth))
        print(data[-1],flush=True)
    result=dict(passed=True,finite=data,tail={k:verify_tail(k) for k in range(5,8)})
    print(result['tail'])
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')

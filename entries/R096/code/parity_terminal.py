"""Exact checks for the first sign change in the odd-parity correction."""
from math import comb,prod,factorial
from fractions import Fraction as F
from pathlib import Path
import json

def closed(N):
    a=F((N-1)**2*2**(N-2)*factorial(N-2),N**2*prod(range(1,2*N-2,2)))
    rho=F(2*N-1,N**2)
    b=(2*N-1)*a*a
    return (b-1+rho*rho)/(2*(N-1)),b
def C(n,j):return comb(n,j) if 0<=j<=n else 0
def direct(N):
    n=2*N
    def Q(t):return t*t*prod(t-N+3+2*i for i in range(N-2))
    den=2**n*Q(N)**2
    rho=F(factorial(n),2**N*factorial(N)*Q(N))
    weight=0
    val=0
    for h in range(N+1):
        def u(x):
            return sum((-1)**j*C(x,j)*C(n-x,2*h-j) for j in range(2*h+1))
        count=sum(C(n,x)*Q(N-x)**2*u(x) for x in range(n+1))
        omega=F(count,den)-rho**2*F(C(N,h)**2,C(n,N))
        assert omega>=0 and (h<N or omega==0)
        weight+=omega
        val+=omega*(1-F((n-1)*h,(N-1)*N))
    assert weight==1-rho*rho
    return val
if __name__=='__main__':
    if not __debug__:raise SystemExit('Use assertions')
    assert closed(8)[1]>1
    table=[]
    for N in range(3,41):
        lam,b=closed(N)
        assert direct(N)==lam and (lam>0 if N>=7 else lam<0)
        assert closed(N+1)[1]>b
        table.append([N,str(lam)])
    result=dict(passed=True,first_positive=7,terminal_values=table)
    print(table[:6])
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')

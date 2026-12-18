"""Integer Newton certificates for four accepted weights. Work over R>=3 and N>=R."""
from fractions import Fraction as F
from math import prod,comb
from pathlib import Path
import json

def values(R,N):
    x=R**2
    y=(R-1)**2
    def f(a):
        v=F(1)
        for i in range(a):v*=F((N-i)*(R+i+1),(R-i)*(N+i+1))
        return v,v*sum(F(1,R+i)-F(1,N+i) for i in range(1-a,a+1))/(2*a)
    f1,d1=f(1)
    f9,d9=f(3)
    h=(f9-f1-8*d1)/64
    g=(d9-d1-16*h)/64
    def H(s):return f1+(s-1)*d1+(s-1)**2*(h+(s-9)*g)
    U=(R+2)*(R+3)
    V=9*(R-1)*(R-2)
    Z=U+9*V
    D=U+V
    z=F(Z,D)
    A=H(x)/(x*(x-z)**2)
    B=(H(y)-A*y*(y-z)**2)/((x-y)*(y-1)**2)
    L=1536*prod((R+i)**2*(N+i)**2 for i in range(-2,4))
    # D**2 clears any remaining denominator after using the positive
    # factor x*(D*x-Z)**2. The two copies actually cancel.
    L*=x*(D*x-Z)**2*(x-y)*(y-1)**2
    entries=[L*(A-g),L*(B+g-A),L*(H(0)-9*B)]
    assert all(x.denominator==1 for x in entries)
    return [int(x) for x in entries]

def transform(v):
    u=[]
    while v:
        u.append(v[0])
        v=[y-x for x,y in zip(v,v[1:])]
    return u

def coeff():
    # R=3+r, N=R+shift+b. Degrees at most 40 in r, 12 in b.
    # Include one redundant difference per variable.
    records={}
    for c,key in enumerate(['first_edge','second_edge','terminal_constant']):
        shift=int(c==2)
        grid=[[values(r,r+shift+b) for b in range(14)] for r in range(3,45)]
        nums=[transform([x[c] for x in row]) for row in grid]
        v=[transform(list(z)) for z in zip(*nums)]
        assert not any(v[-1]) and all(row[-1]==0 for row in v)
        if c==2:
            v=[[row[0]] for row in v]
        assert v[0][0]>0 and all(x>=0 for row in v for x in row)
        rr=max(i for row in v for i,m in enumerate(row) if m)
        bb=max(j for j,row in enumerate(v) if any(row))
        mat=[row[:rr+1] for row in v[:bb+1]]
        # Independent off-grid evaluation of the resulting identity.
        for r,b in [(0,0),(0,20),(19,37),(42,41),(109,137)]:
            if c==2:r=0
            val=sum(comb(b,j)*comb(r,i)*z for j,row in enumerate(mat) for i,z in enumerate(row))
            assert val==values(r+3,r+3+shift+b)[c]
        records[key]=dict(degree_r=rr,degree_b=bb,constant=mat[0][0],
                          positive=sum(z>0 for row in mat for z in row),coefficients=mat)
    return records

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    result=dict(passed=True,domain='r=R-3 >=0, b=N-R >=0 integers for edges, r=0 and b=N-4>=0 for terminal_constant',
                basis='matrix[j][i] times binomial(b,j)*binomial(r,i)',certificates=coeff())
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    print({k:(o['degree_r'],o['degree_b'],o['constant'],o['positive']) for k,o in result['certificates'].items()})

"""Five weights. Exact interpolation, forward differences and synthesis checks."""
from fractions import Fraction as F
from math import prod,comb
from pathlib import Path
import json
AP=[3168,88,2308,-2632,620]
BP=[0,-6912,12672,-6912,1152]
D=[216,70,121,-130,35]
V=[792,-428,68]
G=[54,-23,5]
U=[3936,-4864,2216,-464,40]
J=[264,-294,127,-30,5]

def poly(p,r):return sum(a*r**i for i,a in enumerate(p))
def params(r):
    a,b,d,v,e,u,h=[poly(p,r) for p in (AP,BP,D,V,G,U,J)]
    return F(a,d),F(b,d),F(v,e),F(u,h)
def induction(r):
    a,b,v,u=params(r)
    X=(r+1)**2
    x=r*r
    y=(r-1)**2
    a1,b1,v1,u1=params(r+1)
    assert a1==(X*a+b-64)/(X+a-20)
    assert b1==X*b/(X+a-20)
    assert v1==(64-b)/(20-a)==(x*v-b)/(x+v-a)
    assert u1==b/(a-v)==y*u/(y+u-v)
    return True
def domains(r):
    a,b,d,v,e,u,h=[poly(p,r) for p in (AP,BP,D,V,G,U,J)]
    X=(r+1)**2
    x=r**2
    y=(r-1)**2
    z=(r-2)**2
    return [d,e,h,a,b,v,u,(X-20)*d+a,20*d-a,(x*e+v)*d-e*a,a*e-d*v,
            (y*h+u)*e-h*v,d*x*x-a*x+b,e*y-2*v,h*z-u]
def formulas(r,n):
    def f(a):
        b=F(1)
        for i in range(a):b*=F((n-i)*(r+i+1),(r-i)*(n+i+1))
        return b,b*sum(F(1,r+i)-F(1,n+i) for i in range(1-a,a+1))/(2*a)
    def K(a):
        val,der=f(a)
        u=(val-1)/a**2
        return u,(der-u)/a**2
    f1,d1=K(2)
    f2,d2=K(4)
    h=(f2-f1-12*d1)/144
    g=(d2-d1-24*h)/144
    def H(s):return 1+s*(f1+(s-4)*d1+(s-4)**2*(h+(s-16)*g))
    x,y,z=r**2,(r-1)**2,(r-2)**2
    a,b,v,u=params(r)
    def P(s):return s*s-a*s+b
    A=H(x)/P(x)**2
    B=(H(y)-A*P(y)**2)/((x-y)*y*(y-v)**2)
    C=(H(z)-A*P(z)**2-(x-z)*B*z*(z-v)**2)/((x-z)*(y-z)*(z-u)**2)
    return A,B,C,g
def values(r,n):
    A,B,C,g=formulas(r,n)
    x,y,z=r*r,(r-1)**2,(r-2)**2
    # x,y,z arise from the top 3 levels
    a,b,d,v,e,u,h=[poly(p,r) for p in (AP,BP,D,V,G,U,J)]
    L=(8*256*144**2)*prod((r+i)**2*(n+i)**2 for i in range(-3,5))
    M=(d*x*x-a*x+b)**2*(x-y)*y*(e*y-v)**2*(x-z)*(y-z)*(h*z-u)**2
    vals=[L*M*expr for expr in [A-g,B-A+g,C-B+A-g,1-81*A-144*C]]
    assert all(v.denominator==1 for v in vals)
    return [int(x) for x in vals]

def differences(row):
    result=[]
    while row:
        result.append(row[0])
        row=[v-u for u,v in zip(row,row[1:])]
    return result
def run():
    assert params(4)==(10,9,4,1)
    # The recurrence, after clearing denominators, has degree at most 20
    # in R in each identity. Redundant checks included.
    for r in range(4,90):assert induction(r)
    domain=[]
    for row in zip(*(domains(r) for r in range(4,20))):
        d=differences(list(row))
        assert min(d)>=0 and d[0]>0 and d[-1]==0
        domain.append(d)
    grid=[[values(r,r+b) for b in range(18)] for r in range(4,91)]
    records={}
    for i,key in enumerate(['edge4','edge3','edge2','terminal0']):
        rows=[differences([v[i] for v in row]) for row in grid]
        mat=[differences(list(v)) for v in zip(*rows)]
        if i==3:mat=[row[:1] for row in mat]
        assert all(not any(row[82:]) for row in mat) and not any(mat[-1])
        dr=max(k for row in mat for k,v in enumerate(row) if v)
        db=max(j for j,row in enumerate(mat) if any(row))
        arr=[row[:dr+1] for row in mat[:db+1]]
        assert min(map(min,arr))>=0 and arr[0][0]>0
        for a,b in [(0,0),(1,1),(80,22),(122,135),(201,17)]:
            if i==3:a=0
            assert sum(comb(a,k)*comb(b,j)*value for j,row in enumerate(arr)
                       for k,value in enumerate(row))==values(a+4,a+4+b)[i]
        records[key]=dict(degree_R=dr,degree_gap=db,positive=sum(v>0 for row in arr for v in row),
                          constant=arr[0][0],coefficients=arr)
    return dict(passed=True,recurrences=True,positive_domains=domain,
                basis='entry [j][i] multiplies binom(N-R,j) times binom(R-4,i). terminal0 uses R=4.',
                certificates=records)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    result=run()
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    print({k:(v['degree_R'],v['degree_gap'],v['positive']) for k,v in result['certificates'].items()})

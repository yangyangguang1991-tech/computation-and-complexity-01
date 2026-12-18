"""Compare rational synthesis with the closed forms, and certify interpolation in the power basis.
No nonstandard dependencies. Run with the directory containing the two other scripts.
"""
from pathlib import Path
import sys,json
from math import prod,factorial,comb
from fractions import Fraction as F
sys.path.insert(0,str(Path(__file__).resolve().parent))
from minority_synthesis import build

class P(dict):
    # Sparse integer polynomials in R and N
    def __init__(self,u=0):
        if isinstance(u,dict):super().__init__((i,v) for i,v in u.items() if v)
        else:super().__init__({(0,0):u} if u else {})
    def __add__(self,other):
        v=self.copy()
        for i,b in P(other).items():v[i]=v.get(i,0)+b
        return P(v)
    __radd__=__add__
    def __neg__(self):return P({i:-b for i,b in self.items()})
    def __sub__(self,other):return self+(-other)
    def __rsub__(self,other):return (-self)+other
    def __mul__(self,other):
        v={}
        for (a,b),m in self.items():
            for (c,d),n in P(other).items():v[a+c,b+d]=v.get((a+c,b+d),0)+m*n
        return P(v)
    __rmul__=__mul__
    def __pow__(self,n):return prod([self]*n,start=P(1))
    def div(self,a):
        assert all(v%a==0 for v in self.values())
        return P({k:v//a for k,v in self.items()})
    def at3(self):return sum((v*3**a*N**b for (a,b),v in self.items()),start=P())

R=P({(1,0):1})
N=P({(0,1):1})
def numerator(a,derivative):
    factors=[q+i for i in range(-2,4) for q in (R,N) for _ in range(2)]
    for j in range(a):
        factors.remove(R-j)
        factors.remove(N+j+1)
        factors.extend([N-j,R+j+1])
    if not derivative:return 1536*prod(factors)
    res=P()
    for j in range(1-a,a+1):
        for term,sign in [(R+j,1),(N+j,-1)]:
            copy=factors[:]
            copy.remove(term)
            res+=sign*prod(copy)
    return (1536*res).div(2*a)
def symbolic():
    f1,d1,f9,d9=[numerator(a,der) for a in [1,3] for der in [0,1]]
    h=(f9-f1-8*d1).div(64)
    g=(d9-d1-16*h).div(64)
    def H(s):return f1+(s-1)*d1+(s-1)**2*(h+(s-9)*g)
    x,y=R**2,(R-1)**2
    U,V=(R+2)*(R+3),9*(R-1)*(R-2)
    Z,D=U+9*V,U+V
    den=x*(D*x-Z)**2*(x-y)*(y-1)**2
    A=H(x)*D**2*(x-y)*(y-1)**2
    B=x*(D*x-Z)**2*H(y)-y*(D*y-Z)**2*H(x)
    return [A-den*g,B+den*g-A,(den*H(0)-9*B).at3()]
def falling(u,d):return prod((u-i for i in range(d)),start=P(1))

def checkcert():
    rec=json.loads(Path(__file__).with_name('minority_four.json').read_text(encoding='utf8'))
    keys=['first_edge','second_edge','terminal_constant']
    result=[]
    for k,p in zip(keys,symbolic()):
        a=rec['certificates'][k]['coefficients']
        assert a[0][0]>0 and min(map(min,a))>=0
        d=max(map(len,a))-1
        b=len(a)-1
        scale=factorial(d)*factorial(b)
        variable=N-R if k!=keys[-1] else N-4
        us=[falling(R-3,i) for i in range(d+1)]
        vs=[falling(variable,j) for j in range(b+1)]
        actual=P()
        for j,row in enumerate(a):
            u=sum((us[i]*(v*(scale//(factorial(i)*factorial(j)))) for i,v in enumerate(row)),start=P())
            actual+=u*vs[j]
        assert actual==scale*p,k
        result.append(dict(name=k,monomials=len(p),identity=True))
    return result

def run():
    cases=0
    for n in range(2,14):
        for m in range(n):
            case=build(n,m,True)
            assert isinstance(case,dict)
            cases+=1
            if m not in (2,3):continue
            for k,edges in zip(range(n,0,-1),case['edges']):
                if k<m:continue
                radius=n-k+m
                mult=prod(j*j for j in range(radius+1,n+1))
                def f(u):
                    return prod((F(j*j,j*j-u) for j in range(radius+1,n+1)),start=F(1))
                def der(u):
                    return f(u)*sum(F(1,j*j-u) for j in range(radius+1,n+1))
                x=radius**2
                if m==2:
                    z=F(1)
                    for j in range(3,radius+1):z=(j*j*z)/(j*j+z-4)
                    B=(f(4)-1)/4
                    C=(der(4)-B)/4
                    A=(1+B*x+C*x*(x-4))/(x-z)**2
                    assert F(edges[k-2])*mult==A-C
                else:
                    z=F(4)
                    for j in range(4,radius+1):z=(j*j*z-9)/(j*j+z-10)
                    h=(f(9)-f(1)-8*der(1))/64
                    g=(der(9)-der(1)-16*h)/64
                    def H(s):return f(1)+(s-1)*der(1)+(s-1)**2*(h+(s-9)*g)
                    y=(radius-1)**2
                    A=H(x)/(x*(x-z)**2)
                    B=(H(y)-A*y*(y-z)**2)/((x-y)*(y-1)**2)
                    assert F(edges[k-3])*mult==A-g>0
                    assert F(edges[k-2])*mult>=B+g-A>0
    return cases

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    report=dict(passed=True,power_basis=checkcert(),exact_syntheses=run(),range='2<=N<=13, 0<=m<N')
    s=json.dumps(report,indent=2)+'\n'
    Path(__file__).with_suffix('.json').write_text(s,encoding='utf8')
    print(s,end='')

"""Five-weight certificates. Independent expansion in the power basis and exact algorithm tests."""
from pathlib import Path
import sys,json
from fractions import Fraction as F
from math import prod,factorial
sys.path.insert(0,str(Path(__file__).resolve().parent))
from minority_check import P,N,R,falling
from minority_synthesis import build
from exception_five import params,formulas

def at4(p):
    return sum((v*4**a*N**b for (a,b),v in p.items()),start=P())
def polynomial(values,t=R):
    return sum((a*t**i for i,a in enumerate(values)),start=P())
def coefficients(t):
    return tuple(polynomial(p,t) for p in [
       (3168,88,2308,-2632,620), (0,-6912,12672,-6912,1152),
       (216,70,121,-130,35),(792,-428,68),(54,-23,5),
       (3936,-4864,2216,-464,40),(264,-294,127,-30,5)])
def identities():
    a,b,d,v,e,u,h=coefficients(R)
    t,l,q,w,g,p,j=coefficients(R+1)
    X=(R+1)**2
    x=R**2
    y=(R-1)**2
    assert t*((X-20)*d+a)==q*(X*a+b-64*d)
    assert l*((X-20)*d+a)==q*X*b
    assert w*(20*d-a)==g*(64*d-b)
    assert w*(x*e*d+v*d-e*a)==g*(x*v*d-e*b)
    assert p*(a*e-d*v)==j*b*e
    assert p*(y*h*e+u*e-h*v)==j*y*u*e

def direct():
    prefactor=8*256*144**2
    factors=[q+i for i in range(-3,5) for q in (R,N) for count in range(2)]
    L=prefactor*prod(factors)
    def value(a):
        t=factors[:]
        for i in range(a):
            t.remove(R-i)
            t.remove(N+i+1)
            t.extend((N-i,R+i+1))
        f=prefactor*prod(t)
        derivative=P()
        for j in range(1-a,a+1):
            copy=t[:]
            copy.remove(R+j)
            copy.remove(N+j)
            derivative+=(prefactor//(2*a))*(N-R)*prod(copy)
        K=(f-L).div(a*a)
        return K,(derivative-K).div(a*a)
    f,d=value(2)
    f2,d2=value(4)
    h=(f2-f-12*d).div(144)
    g=(d2-d-24*h).div(144)
    def H(s):return L+s*(f+(s-4)*d+(s-4)**2*(h+(s-16)*g))
    a,b,D,V,E,U,J=coefficients(R)
    x=R**2
    y=(R-1)**2
    z=(R-2)**2
    def p(s):return D*s*s-a*s+b
    M4=p(x)**2
    M3=(x-y)*y*(E*y-V)**2
    M2=(x-z)*(y-z)*(J*z-U)**2
    def rem(s):return H(s)*M4-H(x)*p(s)**2
    A=H(x)*D**2*M3*M2
    B=rem(y)*E**2*M2
    C=(rem(z)*M3-(x-z)*rem(y)*z*(E*z-V)**2)*J**2
    lead=M4*M3*M2*g
    constant=M4*M3*M2*L
    return [A-lead,B-A+lead,C-B+A-lead,at4(constant-81*A-144*C)]

def verify():
    identities()
    data=json.loads(Path(__file__).with_name('exception_five.json').read_text(encoding='utf8'))
    result=[]
    for key,target in zip(['edge4','edge3','edge2','terminal0'],direct()):
        a=data['certificates'][key]['coefficients']
        assert a[0][0]>0 and min(map(min,a))>=0
        d=max(map(len,a))-1
        b=len(a)-1
        scale=factorial(d)*factorial(b)
        variable=N-R if key!='terminal0' else N-4
        us=[falling(R-4,i) for i in range(d+1)]
        vs=[falling(variable,j) for j in range(b+1)]
        actual=P()
        for j,row in enumerate(a):
            u=sum((us[i]*(v*(scale//(factorial(i)*factorial(j)))) for i,v in enumerate(row)),start=P())
            actual+=u*vs[j]
        assert actual==scale*target,key
        result.append(dict(name=key,power_basis_terms=len(target),identity=True))
    return result

def algorithms():
    cases=[]
    for n in range(5,19):
        case=build(n,4,True)
        assert isinstance(case,dict)
        for k,edges in zip(range(n,3,-1),case['edges']):
            radius=n-k+4
            mult=prod(j*j for j in range(radius+1,n+1))
            A,B,C,g=formulas(radius,n)
            assert F(edges[k-4])*mult==A-g
            assert F(edges[k-3])*mult==B-A+g
            assert F(edges[k-2])*mult==C-B+A-g
        cases.append(dict(N=n,stages=n,matched_edges=(n-3)*3))
    return cases
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    result=dict(passed=True,symbolic_recurrences=True,power_basis=verify(),synthesis=algorithms())
    s=json.dumps(result,indent=2)+'\n'
    Path(__file__).with_suffix('.json').write_text(s,encoding='utf8')
    print(s,end='')

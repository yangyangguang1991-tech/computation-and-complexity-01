"""Exact arithmetic for three-qubit variance and a finite product-state lower bound.
Python >= 3.10. No third-party modules. Do not run with -O.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb,isqrt
from pathlib import Path
import json
if not __debug__: raise RuntimeError("assertions required")
# A = diag(d)/10 + sqrt(51)/10 * F, F exchanges complementary mixed-weight strings.
d = [10,-7,-7,7,-7,7,7,-10]
assert all(d[x]==-d[x^7] and d[x]**2+51*(x not in (0,7))==100 for x in range(8))
# Integer-valued Gaussian pairs represented by built-in complex with integral
# real and imaginary parts. All operations below have magnitude < 10^7 < 2^53.
# Local numerator of projector 2P and of snapshot 2(3P-I).
def local(axis,s,t):
    if axis=='Z': return ((1+t*s,0),(0,1-t*s))
    b=t*s if axis=='X' else -1j*t*s
    return ((1,b),(b.conjugate(),1))
def entry(mats,x,y):
    w=1
    for j,m in enumerate(mats):
        w*=m[(x>>j)&1][(y>>j)&1]
    return w
def integer(x):
    assert x.imag==0 and x.real==int(x.real) and abs(x)<10**7
    return int(x.real)
def direct(inputs):
    den=mass=pos=0
    lin=[0,0]; sq=[0,0]
    for axes in product("XYZ",repeat=3):
        for signs in product((1,-1),repeat=3):
            P,R=([local(a,s,t) for a,s in zip(axes,signs)] for t in [1,3])
            w=integer(sum(entry(P,x,x) for x in inputs))
            assert w>=0
            u=integer(sum(d[x]*entry(R,x,x) for x in range(8)))
            v=integer(sum(entry(R,x,x^7) for x in range(1,7)))
            den+=1;pos+=w>0;mass+=w
            lin[0]+=w*u;lin[1]+=w*v
            sq[0]+=w*(u*u+51*v*v);sq[1]+=2*w*u*v
    assert den==216 and mass==216*len(inputs) and lin[1]==sq[1]==0
    mu=Q(lin[0],mass*80);m=Q(sq[0],mass*80**2)
    assert mu==Q(sum(d[x] for x in inputs),10*len(inputs))
    assert m==Q(1107,40)
    return dict(all=den,positive=pos,mean=str(mu),second=str(m),variance=str(m-mu*mu))
# Independent direct diagonal-sector calculation, includes all antidiagonal entries.
def block(x):
    D=0
    for y,z in product(range(8),repeat=2):
        m=1
        for j in range(3):
            if ((y^z)>>j)&1:m*=-1
            elif not (((x^y)>>j)&1):m*=3
        D+=m*d[y]*d[z]
    return Q(D+6*27*51,800)
prod=direct((0,))
mix=direct((0,7))
assert block(0)==block(7)==Q(mix['second'])
a=Q(3,40);b=Q(31,40)
assert Q(27)-72*a*a+6*a*a+18*a*b==Q(1107,40)
assert Q(mix['variance'])>27 and Q(prod['variance'])<27 and Q(prod['second'])**2-1>3**6
def rational_product():
    # Pure input tensor (2,1)/sqrt(5). Use a separate rational involution.
    c=[5,-4,-4,4,-4,4,4,-5]
    assert all(c[x]==-c[7-x] and c[x]**2+9*(x not in (0,7))==25 for x in range(8))
    total=nz=first=second=0
    for record in product(product("XYZ",(1,-1)),repeat=3):
        w=1; mats=[]
        for s,t in record:
            w*=5+dict(X=4,Y=0,Z=3)[s]*t
            mats.append(local(s,t,3))
        val=integer(sum(c[x]*entry(mats,x,x) for x in range(8))
                   -3*sum(entry(mats,x,x^7) for x in range(1,7)))
        total+=w;nz+=w>0
        first+=w*val;second+=w*val**2
    assert total==30**3 and nz==216
    mean=Q(first,total*40);moment=Q(second,total*1600)
    assert mean==Q(27,625) and moment==27+Q(63,625)
    assert moment-mean**2>27
    return dict(all=216,positive=nz,mean=str(mean),second=str(moment),variance=str(moment-mean**2),excess=str(moment-mean**2-27))
pure3=rational_product()
# Binary masks on a shell. Check the exact lower bound implied by the moment proof.
# D is the degree and M is the number of vertices of the shell.
def lo(k,m,h):
    assert 0<h<=min(m,k-m)
    r=k-2*h;i=m-h
    D=comb(m,h)*comb(k-m,h)
    M=comb(k,m)
    t=sum(comb(i,j)*comb(r-i,j)*3**(r-i-j) for j in range(1+min(i,r-i)))
    moments=Q(M*3**(2*h)*t,2**k)
    # Pick +- signs by the 2k-th trace moment. One can take norm^2 <= 4 k D.
    val=moments/(4*k)
    return dict(k=k,m=m,d=2*h,degree_bits=D.bit_length(),digits=len(str(val.numerator)),over_3k=float(val/3**k),base=float(val/3**k)**(1/k)*3)
def best(k):
    from math import sqrt
    a=(11-sqrt(13))/4;b=2.25/a;u=2*a-3
    theta=b/(a+b);p=b*u*u/(a+b*u*u)
    m=round(k*theta);h=round((m-p*k)/(1-2*p))
    return lo(k,m,h)
bounds=[best(k) for k in [10,64,256,512,1024,2048,4096]]
assert bounds[4]['over_3k']>1
result=dict(separable=mix,product=prod,pure_three=pure3,diagonal_block=str(block(0)),product_twice_variance=str(Q(prod['second'])**2-1),shell_bounds=bounds)
print(json.dumps(result,indent=2))
Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')

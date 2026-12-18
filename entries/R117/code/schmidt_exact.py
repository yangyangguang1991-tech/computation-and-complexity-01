"""Exact certificates for classical shadows on inputs of entanglement depth two.
Only Python standard library. Variables are x,y,z,t,m,l,u in that order;
the fifth is kept fixed when solving the stationary system."""
import itertools as it, math, json
from pathlib import Path
from fractions import Fraction as Q
if not __debug__:raise RuntimeError('assertions required')
names='xyztmlu'
N=len(names);empty=(0,)*N
class Poly:
 def __init__(self,v):
    self.a=v if type(v) is dict else ({empty:Q(v)} if v else {})
 def __neg__(self):return Poly({e:-a for e,a in self.a.items()})
 def __add__(self,p):
    if not isinstance(p,Poly):p=Poly(p)
    z=self.a.copy()
    for e,a in p.a.items():
        z[e]=z.get(e,0)+a
        if not z[e]:del z[e]
    return Poly(z)
 __radd__=__add__
 def __sub__(self,p):return self+(-p)
 def __rsub__(self,p):return (-self)+p
 def __mul__(self,p):
    if not isinstance(p,Poly):p=Poly(p)
    z={}
    for i,a in self.a.items():
        for j,b in p.a.items():
            e=tuple(c+d for c,d in zip(i,j))
            z[e]=z.get(e,0)+a*b
    return Poly({e:a for e,a in z.items() if a})
 __rmul__=__mul__
 def __pow__(self,n):
    assert n>=0
    z=Poly(1)
    for i in range(n):z=z*self
    return z
 def diff(self,j):
    z={}
    for e,a in self.a.items():
        if e[j]:
            f=list(e);f[j]-=1;z[tuple(f)]=a*e[j]
    return Poly(z)
 def value(self,xs):
    z=0
    for e,a in self.a.items():
        v=a
        for x,n in zip(xs,e):
            if n:v=v*(x**n)
        z+=v
    return z
 def degree(self):return max(map(sum,self.a),default=0)
def Sym(rows):
 return [[rows[min(i,j)][max(i,j)-min(i,j)] for j in range(len(rows))] for i in range(len(rows))]
def det(A):
 if not A:return 1
 if len(A)==1:return A[0][0]
 return sum((-1)**j*s*det([r[:j]+r[j+1:] for r in A[1:]]) for j,s in enumerate(A[0]))
def blocks(x,y,z,t,m):
 c=1+t*t;p=t*t;q=t*Q(1,4)
 f=Sym([[(x*x-Q(9,4))*c+2*p,(z*z-Q(1,4))*c,Q(3,2)*c-p,2*(x*z*c-q)],
        [(y*y-Q(1,4))*c-2*p,Q(1,2)*c+p,2*(y*z*c-q)],
        [2*(m*m-1)*c,-4*q],
        [2*(x*y+z*z-Q(9,4))*c]])
 def g(s):
    return Sym([[(m*x-Q(9,4))*c+Q(3,2)*p-s*q,(m*z+s*Q(3,4))*c-q],
                [(m*y-Q(3,4))*c-Q(3,2)*p-s*q]])
 return f,g(1),g(-1),x*y-z*z-Q(9,4),m*m-Q(1,2),m*m-Q(9,4)
V=[Poly({tuple(int(i==j) for i in range(N)):Q(1)}) for j in range(N)]
x,y,z,t,m,l,u=V
f0,g0,g1,d0,d1,d2=blocks(x,y,z,t,m)
cost=x*x+y*y+2*z*z+2*m*m
f=det(f0)*1000;g=det(g0)
lag=cost-l*f-u*g
ids=[0,1,2,3,5,6]
eqs=[lag.diff(j) for j in ids]
jac=[[eq.diff(j) for j in ids] for eq in eqs]
def inverse(A):
 n=len(A);m=[list(row)+[Q(u==i) for u in range(n)] for i,row in enumerate(A)]
 for i in range(n):
    r=max(range(i,n),key=lambda r:abs(m[r][i]))
    m[i],m[r]=m[r],m[i]
    h=m[i][i]
    m[i]=[u/h for u in m[i]]
    for j in range(n):
        if j!=i:
            d=m[j][i];m[j]=[v-d*w for v,w in zip(m[j],m[i])]
 return [a[n:] for a in m]
def mv(A,v):return [sum(x*y for x,y in zip(row,v)) for row in A]
def evaluate(p,L):return [[s.value(p) for s in row] for row in L]
nums=[18486103216781927440043551120977539420865642231033882533727753710173503403,
12173763854517940760084653576734479639611650020519496868588084439499340359,
168410726789380151953037141124542016436646472848793961615425520768541,
210896689936225288280600413931057831603216950799514054177204695536797876,
15000000000000000000000000000000000000000000000000000000000000000000000000,
1126721186756642184893243827893465531968197162346363060967479831390625719,
12419140477515899166066687502776874858305523854031338269523728133335552953]
center=[Q(k,10**73) for k in nums]
eps=Q(1,10**40)
def dec(q,d=12,up=False):
    i=-math.floor(-q*10**d) if up else math.floor(q*10**d)
    a,b=divmod(abs(i),10**d)
    return ('-' if i<0 else '')+str(a)+'.'+str(b).rjust(d,'0')
def contraction():
    assert center[4]==Q(3,2) and max(map(abs,center))+eps<2
    residual=max(abs(e.value(center)) for e in eqs)
    inv=inverse(evaluate(center,jac))
    norm=max(sum(abs(h) for h in row) for row in inv)
    upper=max(sum(abs(a)*sum(e)**2*2**sum(e) for e,a in q.a.items()) for q in eqs)
    assert norm<140 and residual<Q(1,10**68) and upper<2*10**13
    # Jacobian Lipschitz in row-sum norm. upper already bounds the sum
    # of absolute second derivatives of each polynomial across both indices.
    assert norm*upper*eps<Q(1,2) and norm*residual<eps/2
    return dict(radius='1e-40',residual_below='1e-68',inverse_inf_below=140,hessian_total_bound=int(math.ceil(upper)))
class I:
 """Closed rational intervals. No floating point arithmetic in the verifier."""
 def __init__(self,lo,hi=None):
    if isinstance(lo,I):self.a,self.b=lo.a,lo.b
    else:self.a=Q(lo);self.b=self.a if hi is None else Q(hi)
    assert self.a<=self.b
 def __neg__(self):return I(-self.b,-self.a)
 def __sub__(self,u):return self+(-u)
 def __rsub__(self,u):return -self+u
 def __add__(self,u):
    if isinstance(u,U):return NotImplemented
    w=I(u);return I(self.a+w.a,self.b+w.b)
 __radd__=__add__
 def __mul__(self,u):
    if isinstance(u,U):return NotImplemented
    w=I(u);v=(self.a*w.a,self.a*w.b,self.b*w.a,self.b*w.b)
    return I(min(v),max(v))
 __rmul__=__mul__
 def __truediv__(self,u):
    w=I(u);assert w.a*w.b>0
    return self*I(1/w.b,1/w.a)
 def __pow__(self,n):
    assert n>=0
    v=I(1)
    for _ in range(n):v*=self
    return v
 def rounded(self,d=30):
    return I(Q(math.floor(self.a*10**d),10**d),Q(math.ceil(self.b*10**d),10**d))
 def bounds(self,d=12):return [dec(self.a,d),dec(self.b,d,True)]
 def haszero(self):return self.a<=0<=self.b
class U:
 """Univariate polynomial, interval coefficients in ascending order."""
 def __init__(self,u):
    if isinstance(u,U): self.a=u.a[:]
    else:self.a=[I(w) for w in (u if isinstance(u,list) else [u])]
 def __neg__(self):return U([-w for w in self.a])
 def __add__(self,v):
    return U([x+y for x,y in it.zip_longest(self.a,U(v).a,fillvalue=I(0))])
 __radd__=__add__
 def __sub__(self,u):return self+(-u)
 def __rsub__(self,u):return -self+u
 def __mul__(self,u):
    w=U(u);r=[I(0)]*(len(self.a)+len(w.a)-1)
    for i,x in enumerate(self.a):
        for j,y in enumerate(w.a):r[i+j]+=x*y
    return U(r)
 __rmul__=__mul__
 def drop2(self):
    assert all(x.haszero() for x in self.a[:2])
    return U(self.a[2:])
 def bern(self,a,b):
    n=len(self.a)-1
    # coefficients in x of p(a+(b-a)x)
    c=[(b-a)**i*sum(self.a[j]*(math.comb(j,i)*a**(j-i)) for j in range(i,n+1)) for i in range(n+1)]
    return [sum(c[j]*Q(math.comb(i,j),math.comb(n,j)) for j in range(i+1)) for i in range(n+1)]
pi=[I(q-eps,q+eps) if j!=4 else I(q) for j,q in enumerate(center)]
def root_bracket(v,d=16):
    s=10**d
    return [dec(Q(math.isqrt(math.floor(v.a*s*s)),s),d),dec(Q(1+math.isqrt(math.floor(v.b*s*s)),s),d)]
def path():
    vx,vy,vz,vt,vm,vl,vu=pi
    assert all(p.a>0 for p in pi)
    v=cost.value(pi)
    assert v.a>Q('9.3993653858380') and v.b<Q('9.3993653858381')
    assert Q('0.02108966')<vt.a and vt.b<Q('0.02108968')
    assert lag.diff(4).value(pi).a>2
    dg=evaluate(pi,[[p.diff(j) for j in range(4)] for p in (f,g)])
    z1=Q(77,50000)
    (a,b,c,d),(h,i,j,k)=dg
    e=-c*z1-d;n=-j*z1-k
    x1=(e*i-b*n)/(a*i-b*h);y1=(a*n-e*h)/(a*i-b*h)
    assert (2*vx*x1+2*vy*y1+4*vz*z1).haszero()
    xw=U([vx.rounded(),x1.rounded(),-Q(58,100)])
    yw=U([vy.rounded(),y1.rounded(),Q(69,100)])
    zw=U([vz.rounded(),z1,Q(3,100)])
    tw=U([vt.rounded(),1])
    assert vt.a<Q('0.0211') and vt.b<Q('0.0211') and vt.a>Q('0.0200')
    return (xw,yw,zw,tw),dict(t=vt.bounds(20),squared=v.bounds(20),per_qubit=root_bracket(v,20),x1=x1.bounds(),y1=y1.bounds(),partial_m=lag.diff(4).value(pi).bounds())
def signs(h,near):
    X,Y,Z,T=h; M=Q(3,2)
    ff,gg,gg2,d,e,gap=blocks(X,Y,Z,T,M)
    assert gap==0 and e>0
    tests={'x':X,'antisymmetric':d}
    for name,bl in [('F',ff),('G+',gg),('G-',gg2)]:
        for i in range(1,len(bl)+1):
            p=det([row[:i] for row in bl[:i]])
            remove=near and i==len(bl) and name in ('F','G+')
            if remove:p=p.drop2()
            tests[name+str(i)+('/h2' if remove else '')]=p
    gap=cost.value(pi).rounded()-X*X-Y*Y-2*Z*Z-2*M*M
    tests['cost gap']=gap.drop2() if near else gap
    return tests
def certify(h,near,strict=True):
    tests=signs(h,near)
    if near:
        grid=[-Q(211,10000),Q(0),Q(48,100)]
    else:grid=[Q(1,2),Q(1)]
    res={}
    for name,p in tests.items():
        out=[]
        for aa,bb in zip(grid,grid[1:]):
            z=p.bern(aa,bb)
            lo=min(v.a for v in z)
            if strict:assert lo>0,(name,aa,bb,dec(lo))
            out.append(dec(lo,10))
        res[name]=out
    return res
far=(U([Q(187,100),-Q(32,100)]),U([Q(123,100),Q(32,100)]),U(Q(1,100)),U([0,1]))
# Matrix operations that work with rationals, intervals and symbolic polynomials.
def tr(A):return list(map(list,zip(*A)))
def mm(A,B):
    cols=tr(B)
    return [[sum(x*y for x,y in zip(a,b)) for b in cols] for a in A]
def vct(A):return [x for row in A for x in row]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def fro(A,B):return dot(vct(A),vct(B))
def diag(a):return [[v if j==i else 0 for j in range(len(a))] for i,v in enumerate(a)]
def tensor(A,B):
    return [[x*y for x in a for y in b] for a in A for b in B]
def add(*terms):
    return [[sum(k*M[i][j] for k,M in terms) for j in range(len(terms[0][1][0]))] for i in range(len(terms[0][1]))]
def outer(x,y):return [[a*b for b in y] for a in x]
def adj(A):
 return [[(-1)**(i+j)*det([row[:i]+row[i+1:] for k,row in enumerate(A) if k!=j]) for j in range(len(A))] for i in range(len(A))]
def rnd(A,n=28):return [[I(v).rounded(n) for v in row] for row in A]
def T(i,j):
    # 2T(|i><j|), i,j in {0,1}, using the one-site analytic moment.
    d=[[3,0,0,-1],[0,3,0,0],[0,0,3,0],[-1,0,0,1]]
    c=[[0,0,1,0],[1,0,0,1],[0,0,0,0],[0,0,1,0]]
    if i==j:return d if not i else [r[::-1] for r in d[::-1]]
    return tr(c) if i else c
def two(i,j):
    # 4T_2(|i><j|). Regroup the two row and the two column indices.
    P=tensor(T(i//2,j//2),T(i%2,j%2))
    perm=[(x&9)+((x&2)<<1)+((x&4)>>1) for x in range(16)]
    return [[P[k][l] for l in perm] for k in perm]
def Hmat(x,y,z,m):return [[x,0,0,z],[0,m,0,0],[0,0,m,0],[z,0,0,y]]
def fullT(t):
 return add((Q(1,4),two(0,0)),(t*Q(1,4),two(0,3)),(t*Q(1,4),two(3,0)),(t*t*Q(1,4),two(3,3)))
def sparse(d):return [d.get(k,0) for k in range(16)]
def blockcheck():
    H=Hmat(x,y,z,m);c=1+t*t
    L=add((c,tensor(H,H)),(-1,fullT(t)))
    R=[sparse(w) for w in [{0:1},{15:1},{5:1,10:1},{3:1,12:1},{3:1,12:-1},{5:1,10:-1},{6:1},{9:1}]]
    for s in [1,-1]:
        for a,b,c1,d in [(1,8,13,11),(2,4,14,7)]:
            R+=[sparse({a:1,b:s}),sparse({c1:1,d:s})]
    A=mm(mm(R,L),tr(R))
    parts=[f0,diag([2*c*d0,2*c*d1,c*d2,c*d2])]
    parts+=[[[v*2 for v in r] for r in mat] for mat in [g0,g0,g1,g1]]
    target=diag([0]*16)
    start=0
    for mat in parts:
        for j,row in enumerate(mat):
            target[start+j][start:start+len(mat)]=row
        start+=len(mat)
    assert start==16
    assert all(not (v-w).a for v,w in zip(vct(A),vct(target)))
    return 256
def hidden(A):
    J=[(i%4)*4+i//4 for i in range(16)]
    return [[A[i][j] for j in J] for i in J]
def rr(A):return [[A[4*i+k][4*j+l] for k in range(4) for l in range(4)] for i in range(4) for j in range(4)]
def f4():
    vx,vy,vz,vt,vm,vl,vu=pi
    H=rnd(Hmat(vx,vy,vz,vm));F0,G0,*_=blocks(vx,vy,vz,vt,vm)
    a0=adj(F0);a1=adj(G0)
    b0,d,e,h=[(v/a0[0][0]).rounded() for v in a0[0]]
    r=(a1[0][1]/a1[0][0]).rounded()
    c=1+vt*vt
    w0=(vl*1000*c*a0[0][0]).rounded()
    w1=(vu*c*a1[0][0]/4).rounded()
    w3=(lag.diff(4).value(pi)/6).rounded()
    weights=[w0,w1,w1,w3,w3]
    # b0 is exactly 1. Each vector is normalized by its first nonzero component.
    assert b0.a<=1<=b0.b
    K0=Hmat(1,d,h,e)
    K1=[[0,1,0,0],[0,0,0,0],[1,0,0,r],[0,r,0,0]]
    K3=[sparse({6:1})[i:i+4] for i in range(0,16,4)]
    mats=[K0,K1,tr(K1),K3,tr(K3)]
    V=[vct(L) for L in mats]
    W=rnd(add(*[(a,outer(b,b)) for a,b in zip(weights,V)]))
    assert all((a*dot(v,v)).a>Q(1,3) for a,v in zip(weights,V))
    assert all((w-x).haszero() for w,x in zip(mv(rr(W),vct(H)),vct(H)))
    Y=rr(W)
    for j in range(3):Y=rnd(mm(Y,Y),23)
    eig8=sum(Y[i][i] for i in range(16))
    assert 1<eig8.a<=eig8.b<Q('1.49')
    assert Q(92,100)**8>Q(49,100)
    a=Q(87,125)
    G=[[0,1,0,0],[0,0,0,0],[-1,0,0,-a],[0,a,0,0]]
    P=outer(vct(G),V[0])
    pairs=[(1,0),(0,2),(4,1),(2,3)]
    def cross(A,B):
        M=mm(mm(A,H),tr(B))
        return [M[i][j] for i,j in [(0,1),(3,1),(2,0),(2,3)]]
    Q0=tr([cross(mats[i],mats[j]) for i,j in pairs])
    delta=det(Q0)
    assert not delta.haszero()
    coeff=[(v/delta).rounded() for v in mv(adj(Q0),cross(G,K0))]
    R=add(*[(a,outer(V[i],V[j])) for a,(i,j) in zip(coeff,pairs)])
    assert all((a-b).haszero() for a,b in zip(mv(rr(P),vct(H)),mv(rr(R),vct(H))))
    pnorm=fro(P,P); rnorm=fro(R,R)
    assert pnorm.b<17 and rnorm.b<82
    enorm=I(6)*dot(vct(G),vct(G))**2/(w0*w0)
    assert enorm.b<1100
    rho=rnd([[q/c for q in row] for row in fullT(vt)])
    C=add((Q(1,4),two(0,2)),(vt*Q(1,4),two(3,2))) # times sqrt(c)
    B=add((Q(1,4),two(2,2)))
    def qform(O,M):
        return sum(fro(O,N)**2 for N in [M,tr(M),hidden(M),hidden(tr(M))])
    gain=(qform(C,P)-qform(C,R))/c
    assert -Q('11.70')<gain.a<=gain.b<-Q('11.69')
    BB=fro(B,W)**2
    assert Q(74)<BB.a<=BB.b<Q(75)
    HH=tensor(H,H)
    def costE(S):
        return I(3)*sum(dot(ww,mv(S,ww))**2 for ww in [vct(G),vct(tr(G))])/(w0*w0)
    aE=costE(HH);bE=costE(rho)
    assert 0<aE.a<=aE.b<6500 and 0<(aE-bE).a<=(aE-bE).b<Q('3.72')
    lam=cost.value(pi);assert (lam*lam).b<Q('88.35')
    assert (lam-fro(rho,W)).haszero()
    # Exact zero terms follow from the support pattern. No small tolerance used.
    for N in [P,R]:
        for C0 in [rho,B]:
            assert qform(C0,N).a==qform(C0,N).b==0
    assert fro(C,W).a==fro(C,W).b==0
    assert costE(C).a==costE(C).b==0
    # Cost of normalizing and lower bound for the four-site witness.
    eps4=Q(1,10**5);a4=eps4*eps4
    assert 4*82*eps4<Q(1,27)
    assert Q(92,100)+400*eps4+1100*a4<Q(93,100)
    norm=1+a4*aE/(lam*lam)+20*(1100*a4)**2
    ratio=(lam*lam+a4*(bE-2*gain+BB)+a4*a4*costE(B))/((1+a4)*norm)
    assert (ratio-lam*lam).a>4*a4
    assert ratio.a>Q('3.065838447450')**4
    assert Q('3.06583844744599512549')**2<lam.a<=lam.b<Q('3.06583844744599512550')**2
    assert 5*Q(1,10**10)<(ratio-lam*lam).a
    return dict(k0=[d.bounds(),e.bounds(),h.bounds()],offdiag=r.bounds(),
                weights=[v.bounds() for v in [w0,w1,w3]],trace_power8=eig8.bounds(),cross_det=delta.bounds(),
                coeff=[w.bounds() for w in coeff],norm2_P=pnorm.bounds(),norm2_R=rnorm.bounds(),
                norm_E_bound=enorm.bounds(),gain=gain.bounds(),odd=BB.bounds(),HH_E=aE.bounds(),
                HH_minus_T_E=(aE-bE).bounds(),eps='1e-5',normalized_ratio_lower=ratio.bounds(20),
                certified_increment=(ratio-lam*lam).bounds(19))
def main():
    root=contraction()
    h,p=path()
    proof=dict(root=root,solution=p,blocks=blockcheck(),near=certify(h,True),far=certify(far,False),four=f4())
    print(json.dumps(proof,indent=2))
    Path(__file__).with_suffix('.json').write_text(json.dumps(proof,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':main()

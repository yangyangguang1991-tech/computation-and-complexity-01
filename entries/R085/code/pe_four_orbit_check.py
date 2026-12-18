"""Independent interval replay of all 24 directions, including sign changes and swaps.
Python 3.10+, no packages. Input data is embedded in the original research note.
"""
import json, hashlib, itertools, math
from pathlib import Path
if not __debug__:raise RuntimeError('Run with assertions enabled')
note=Path(__file__).resolve().with_name('pe_four_closure_note.md')
src=note.read_text(encoding='utf8')
D=json.loads(src.split('\n'+'```json\n')[1].split('\n```')[0])
S=10**34
class Box:
    __slots__=('a','b')
    def __init__(self,a,b=None):
        if b is None:
            if isinstance(a,Box):self.a,self.b=a.a,a.b
            else:
                assert type(a) is int
                self.a=self.b=S*a
        else:
            assert a<=b
            self.a,self.b=a,b
    def __add__(self,v):
        v=Box(v)
        return Box(self.a+v.a,self.b+v.b)
    __radd__=__add__
    def __neg__(self):return Box(-self.b,-self.a)
    def __sub__(self,v):return self+(-Box(v))
    def __rsub__(self,v):return Box(v)+(-self)
    def __mul__(self,v):
        v=Box(v)
        x=(self.a*v.a,self.b*v.a,self.a*v.b,self.b*v.b)
        return Box(min(x)//S,-(-max(x)//S))
    __rmul__=__mul__
    def __truediv__(self,v):
        v=Box(v)
        assert v.a>0
        return self*Box(S*S//v.b,-(-S*S//v.a))
    def sqrt(self):
        assert self.a>=0
        return Box(math.isqrt(S*self.a),math.isqrt(S*self.b)+1)
    def pos(self):return Box(max(0,self.a),max(0,self.b))
    def same(self,v):return self.a<=v.b and v.a<=self.b

def num(a,b):
    assert S%b==0 and type(a) is int
    return Box(a*(S//b),a*(S//b))
def dp(A,B):
    assert len(A)==len(B)
    return sum(u*v for u,v in zip(A,B))
def mul(v,m):return tuple(a*m for a in v)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def cross(a,b):
    return tuple(a[j]*b[k]-a[k]*b[j] for j,k in [(1,2),(2,0),(0,1)])
h=[num(575,1000),num(5797,10000)]
b=[(1-x*x).sqrt() for x in h]
N=[(b[0],Box(0),h[0]),(-b[0],Box(0),h[0]),(Box(0),b[1],-h[1]),(Box(0),-b[1],-h[1])]
c=[num(6954,10000),num(4954,10000)]
s=[(1-x*x).sqrt() for x in c]
C=(c[0]*s[1]*h[1]+c[1]*s[0]*h[0])/(s[1]*h[1]+s[0]*h[0])
sn=(1-C*C).sqrt()
price=[sn/(sn+1-C*x) for x in c]
opt=Box(1)/(2*sum(price))
T=C*opt/(1+sn)
for i in range(2):
    p=opt*price[i]
    assert ((opt-p)/2).a>S//16
    assert (T*p*(1-c[i])/(opt-p)).a>S//100
pairs=list(itertools.combinations(range(4),2))
def chord(g):
    i,j=pairs[(g%12)//2]
    d=cross(N[i],N[j])
    length=dp(d,d).sqrt()
    assert length.a>4*S//5
    a=mul(d,Box((-1)**(g%2))/length)
    def endpoint(i):
        # Derived directly from the rotation and dual matrix, also in reverse orientation.
        k=i//2
        p=opt*price[k]
        R=add(mul(a,c[k]),mul(cross(N[i],a),s[k]*(1 if g<12 else -1)))
        return mul(sub(mul(a,T),mul(R,p)),Box(1)/(opt-p))
    return a,endpoint(i),endpoint(j)
G=[chord(g) for g in range(24)]
def node(g,q):
    a,b,c=G[g]
    w=num(q,100000)
    v=add(mul(b,1-w),mul(c,w))
    return (a,v) if g<12 else (v,a)
def image(rep,F):
    dx,dy,sig=F
    det=dx*dy
    p=(1,0) if dx==-1 else (0,1)
    p+=((3,2) if dy==-1 else (2,3))
    i,j=pairs[rep//2]
    ii,jj=p[i],p[j]
    rev=ii>jj
    k=2*pairs.index(tuple(sorted((ii,jj))))+int(sig*det*(-1 if rev else 1)*(-1)**(rep%2)<0)
    return k+(12 if det<0 else 0),rev
def undo(point,F):
    dx,dy,sig=F
    x,y=point
    if dx*dy<0:x,y=y,x
    def tr(v):return (v[0]*(sig*dx),v[1]*(sig*dy),v[2]*sig)
    return tr(x),tr(y)
SG=list(itertools.product((1,-1),repeat=3))
def track(g):return set(image(g,F)[0] for F in SG)
for j in (10,0,2,4):
    for F in SG:
        k,rev=image(j,F)
        for t in [0,100000]:
            v=undo(node(k,100000-t if rev else t),F)
            q=node(j,t)
            assert all(x.same(y) for a,b in zip(q,v) for x,y in zip(a,b))
assert sorted(map(len,map(track,[10,0,2,4])))==[4,4,8,8]
assert len(set.union(*(track(g) for g in (10,0,2,4))))==24

def af(F,A):return F[0]+dp(F[1:],A)
def values(raw):
    assert all(type(z) is int and abs(z)<=10**11 for z in raw)
    return tuple(num(z,10**11) for z in raw)
minimum=S
sign=S
tests=rows=count=0
live=set(range(24))
idx=0
lo,hi=0,100000
def stage(rep,retain):
    global idx,minimum,sign,tests,rows,count
    g,R=D[idx]
    idx+=1
    assert g==rep
    covered={k:[] for k in track(rep)}
    orig={k:[node(k,t) for t in [lo,hi]] for k in live}
    for F in SG:
        k,rev=image(rep,F)
        assert k in live
        A,Y=undo(orig[k][int(rev)],F)
        U,Z=undo(orig[k][1-int(rev)],F)
        off=[undo(obj,F) for j in live if j!=k for obj in orig[j]]
        for u,v,M,terms in R:
            assert lo<=u<=v<=hi
            covered[k].append((100000-v,100000-u) if rev else (u,v))
            rows+=1
            mat=values(M)
            assert len(mat)==9 and sum(row[0] for row in terms)<=10**11
            w=[Box(0) for _ in off]
            for row in terms:
                tests+=1
                assert len(row)==9 and row[0]>=0
                coeff,*rest=values(row)
                h,r=rest[:4],rest[4:]
                sign=min(sign,af(h,A).a,af(r,Y).a,af(r,Z).a)
                for u0,(x,y) in enumerate(off):
                    aa,bb=af(h,x),af(r,y)
                    w[u0]+=coeff*(aa*bb-aa.pos()*bb.pos())
            for p in [u,v]:
                B=undo(node(k,100000-p if rev else p),F)[1]
                for i,(x,y) in enumerate(off):
                    vec=sub(y,B)
                    val=w[i]+dp(sub(x,A),[dp(mat[j:j+3],vec) for j in [0,3,6]])
                    count+=1
                    minimum=min(minimum,val.a)
    for k,V in covered.items():
        if retain is not None:V.append(retain)
        r=lo
        for a,b in sorted(V):
            assert a<=r
            r=max(r,b)
        assert r==hi
    if retain is None:live.difference_update(covered)
stage(10,None)
stage(0,None)
for a,b in [(39800,59800),(44300,55300),(46800,52800),(48150,51450),(48900,50700),(49300,50300),(49520,50080),(49640,49960),(49710,49890),(49730,49870),(49750,49850),(49761,49839),(49772,49828)]:
    assert lo<a<b<hi
    stage(2,(a,b))
    stage(4,(a,b))
    lo,hi=a,b
stage(4,None)
assert live==track(2) and idx==len(D)
final=min((x[0]*y[0]).a for k in live for x,y in (node(k,lo),node(k,hi)))
out=dict(note_sha256=hashlib.sha256(note.read_bytes()).hexdigest(),denominator=S,
         sign_lower=sign,margin_lower=minimum,final_lower=final,
         transformed_rows=rows,affine_tests=tests,strict_comparisons=count)
print(json.dumps(out,indent=2))
assert final>14*S//100 and minimum>S//10**7 and sign>9*S//10**11
assert (rows,tests,count)==(616,4224,39904)

from fractions import Fraction as F
assert 640**2+32768*424*400 < 6*10**9
assert (F(3,512))**2 > F(1,32768)
tau=F(2,10**11)
assert 4*tau < F(9,10**11)
assert F(1,10**7)-12*tau>=F('9.9e-8')
assert (1+2*36/F('9.9e-8'))/tau <=4*10**19
assert 2/tau==10**11
e=F(1,10**316)
assert (4*10**19)**16*(2*e+4*10**9*F(1,10**1273)/e**3)<F('.026')<F('.07')

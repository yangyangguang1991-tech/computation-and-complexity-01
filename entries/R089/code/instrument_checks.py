"""Exact finite checks for the four-ray support and the KL decomposition.
Python 3.10+, standard library only. Run with assertions enabled.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product, combinations
import json

# Sparse polynomials over Z. A sorted word is a monomial.
def mul(x, y):
    r = Counter()
    for a, i in x.items():
        for b, j in y.items():
            r["".join(sorted(a+b))] += i*j
    return {a:i for a,i in r.items() if i}

def add(x,y,sign=1):
    r = Counter(x)
    for a,i in y.items():
        r[a] += sign*i
    return {a:i for a,i in r.items() if i}

def minors():
    # u=sqrt(q), v=sqrt(eps)
    a,b,c,d,u,v=({x:1} for x in 'abcduv')
    M=[[a,{},c], [{},b,mul(c,add(u,{'':1},-1))],
       [mul(d,add({'':1},v,-1)),d,{}]]
    out = {}
    for (i,j),(k,l) in product(combinations(range(3),2),repeat=2):
        f=add(mul(M[i][k],M[j][l]),mul(M[i][l],M[j][k]),-1)
        out[f"{i+1}{j+1}/{k+1}{l+1}"]=f
    assert out=={
        '12/12':{'ab':1}, '12/13':{'acu':1,'ac':-1}, '12/23':{'bc':-1},
        '13/12':{'ad':1}, '13/13':{'cd':-1,'cdv':1}, '13/23':{'cd':-1},
        '23/12':{'bd':-1,'bdv':1},
        '23/13':{'cd':1,'cdu':-1,'cdv':-1,'cduv':1},
        '23/23':{'cd':1,'cdu':-1}}
    return out

I=(1,0,0,1)
P=(1,0,0,0)
E=(0,1,0,0)
def D(u): return (u,0,0,1)
def mm(x,y):
    return tuple(sum(x[2*i+k]*y[2*k+j] for k in range(2)) for i,j in product(range(2),repeat=2))
def tensor(x,y): return tuple(a*b for a in x for b in y)
def gram(x): return mm((x[0],x[2],x[1],x[3]),x)
def mean(x):
    g=gram(x)
    return F(g[0]-g[3],g[0]+g[3])
def transform(x,u): return (x+u)/(1+u*x)

def check_cohen(u,v):
    q,eps=u*u,v*v
    rays=[(I,P),(P,D(v)),(D(u),E),(E,I)]
    weights=[1-eps,1-q,1-eps,eps*(1-q)]
    gr=[tensor(gram(x),gram(y)) for x,y in rays]
    assert tuple(sum(w*z for w,z in zip(weights,col)) for col in zip(*gr))==tuple((1-q*eps)*z for z in tensor(I,I))
    # Cumulative successful local operators of Cohen's equations (10)-(13).
    # The positive scalar factors have already been extracted as weights.
    A4=mm(E,D(u))
    B3=mm(E,D(v))
    Astep=mm((1,0,0,u),D(u))
    Bstep=mm((1,0,0,v),D(v))
    assert A4==B3==E and Astep==tuple(u*x for x in I) and Bstep==tuple(v*x for x in I)
    # Verify that the 3-by-3 coefficient block gives each actual ray.
    for j,(x,y) in enumerate(rays):
        a,b,c,d=(int(k==j) for k in range(4))
        M=((a,0,c),(0,b,(u-1)*c),((1-v)*d,d,0))
        cols=[tensor(f,g) for f in (I,P,E) for g in (P,D(v),E)]
        coeff=[z for row in M for z in row]
        assert tuple(sum(z*w for z,w in zip(row,coeff)) for row in zip(*cols))==tensor(x,y)
    a,b=(1-q)/(1+q),(1-eps)/(1+eps)
    A,B=(1-u)/(1+u),(1-v)/(1+v)
    pts=[(mean(x),-mean(y)) for x,y in rays]
    assert pts==[(0,-1),(1,b),(-a,1),(-1,0)]
    assert [(transform(x,A),transform(y,-B)) for x,y in pts]==[(A,-1),(1,B),(-A,1),(-1,-B)]
    assert (1-A)/(1+A)==u and (1-B)/(1+B)==v
    assert (1-a)*(1-b)/((1+a)*(1+b))==eps*q
    assert sum(w*(gram(x)[0]+gram(x)[3])*(gram(y)[0]+gram(y)[3])
               *(1+A*xx)*(1-B*yy) for w,(x,y),(xx,yy) in zip(weights,rays,pts))==4*(1-q*eps)

# KL and entropy are represented by integer coefficients of logs of primes,
# multiplied by the common total count. Equality is exact.
@lru_cache(None)
def factors(n):
    assert isinstance(n,int) and n>0
    r=Counter()
    j=2
    while j*j<=n:
        while n%j==0:
            r[j]+=1
            n//=j
        j+=1
    if n>1:
        r[n]+=1
    return tuple(r.items())

def plus(*terms):
    r=Counter()
    for c,v in terms:
        for p,h in v.items():
            r[p]+=c*h
    return {p:h for p,h in r.items() if h}

def L(n): return dict(factors(n))

def sample(seed,blocks,masked):
    # Conditional on the full public record the parties are independent.
    # Within each string a general 2-by-2 table is used.
    W=Counter()
    for hist in product((0,1),repeat=blocks):
        t=sum(x<<i for i,x in enumerate(hist))
        for i,j in product(range(4),repeat=2):
            a=(1-2*(i//2),1-2*(i%2))
            b=(1-2*(j//2),1-2*(j%2))
            na=1+(i*i+7*i*t+3*t+seed*i)%11
            nb=1+(j*j*5+3*j*t+seed+2*j)%13
            for g in (list(product((-1,1),repeat=2)) if masked else [(1,1)]):
                row=tuple(x*y for x,y in zip(a+b,g+g))+((hist[0],g),)+hist[1:]
                W[row]+=(1+(t+seed)%5)*na*nb
    return W

def kl_tables(W,m,masked):
    N=sum(W.values())
    A,B=(0,1),(2,3)
    H=[tuple(range(4,4+j)) for j in range(m+1)]
    C=((3,),(0,)) # C_i=(A before i, B after i)
    @lru_cache(None)
    def table(ids):
        r=Counter()
        for x,w in W.items():
            r[tuple(x[j] for j in ids)]+=w
        return r
    @lru_cache(None)
    def h(ids):
        assert len(ids)==len(set(ids))
        return plus((N,L(N)),*((-w,L(w)) for w in table(ids).values()))
    def hc(x,z): return plus((1,h(x+z)),(-1,h(z)))
    def mi(x,y,z): return plus((1,hc(x,z)),(-1,hc(x,z+y)))
    def defect(X,Z):
        return plus((1,hc(X,Z)),*((-1,hc((j,),C[i]+Z)) for i,j in enumerate(X)))
    K=[defect(A,z) for z in H]
    assert K==[defect(B,z) for z in H]
    assert K[-1]=={} and mi(A,B,H[-1])=={}
    if masked:
        assert K[0]=={} and hc(A,())==hc(B,())=={2:2*N}
    # D(W_AB || U_A U_B) + sum_j I(V_j ; M_j | U_j,H_{j-1}).
    projected=plus((4*N,L(2)),(-1,h(A+B)))
    passive={}
    singles={}
    for j in range(m):
        U,V=(A,B) if j%2==0 else (B,A)
        Z,M=H[j],(4+j,)
        projected=plus((1,projected),(1,mi(V,M,U+Z)))
        bulk=mi(V,M,Z)
        each=plus(*((1,mi((v,),M,C[i]+Z)) for i,v in enumerate(V)))
        assert plus((1,bulk),(-1,each))==plus((1,K[j]),(-1,K[j+1]))
        passive=plus((1,passive),(1,bulk))
        singles=plus((1,singles),(1,each))
    assert plus((1,passive),(-1,singles))==plus((1,K[0]),(-1,K[-1]))
    via_chain=plus((4*N,L(2)),(-1,h(A)),(-1,h(B)),(1,passive),(1,mi(A,B,H[-1])))
    assert via_chain==projected
    # Direct KL against the product of the projected message kernels.
    direct=Counter()
    for row,w in W.items():
        def mass(ids): return table(ids)[tuple(row[i] for i in ids)]
        terms=[(1,L(w)),(-1,L(N)),(4,L(2))]
        for j in range(m):
            U=A if j%2==0 else B
            terms.extend([(1,L(mass(U+H[j]))),(-1,L(mass(U+H[j+1])))])
        for p,v in plus(*terms).items():
            direct[p]+=w*v
    assert projected=={p:v for p,v in direct.items() if v}
    # Verify the mask invariance of the retained B cost plus the first message.
    return plus((2*N,L(2)),(-1,hc(B,H[1]))),N,int(any(K[1:-1]))

def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    grid=[F(1,101),F(1,10),F(1,4),F(1,2),F(3,4),F(9,10),F(100,101)]
    for u,v in product(grid,repeat=2):
        check_cohen(u,v)
    tables=nonzero=steps=0
    for m,seed in product(range(1,6),range(1,6)):
        a,x,r=kl_tables(sample(seed,m,False),m,False)
        b,y,s=kl_tables(sample(seed,m,True),m,True)
        assert plus((y,a))==plus((x,b))
        tables+=2
        steps+=2*m
        nonzero+=r+s
    assert nonzero>0
    print(json.dumps(dict(passed=True,cohen_symbolic_minors=minors(),
         rational_parameter_pairs=len(grid)**2,ray_expansions=4*len(grid)**2,
         two_copy_laws=tables,communication_steps=steps,
         laws_with_nonzero_intermediate_defect=nonzero,
         kl_arithmetic="integer coefficients of logarithms of primes",
         status="finite regression including non-causal auxiliary laws, not a proof of the theorems"),
         indent=2,sort_keys=True))

if __name__=="__main__":
    main()

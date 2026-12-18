"""Exact signs of the alternating family's edges. Standard library only.
Use python -I -B symmetric_signs.py 12 to include m through 12.
"""
import sys,json,hashlib
from pathlib import Path
from math import gcd,lcm,prod,comb
from fractions import Fraction as F
sys.path.insert(0,str(Path(__file__).resolve().parent))
from symmetric_polys import (trim,add,sub,mul,scale,at,shift,product,divexact,central,directions)

def verify_directions(m,tab):
    """Test the identities by substitution in the original two-channel map."""
    for j,T in enumerate(tab):
        assert len(T)==j+1
        assert T[-1][0]>0 and min(T[-1])>=0
        assert [at(p,0) for p in T]==scale(central(j),T[-1][0])
        if j==0:continue
        U=tab[j-1]
        x=[j*j,2*j,1]
        low=[]
        high=[]
        for i in range(j):
            v=mul(T[i-1],U[-1]) if i else []
            z=mul(x,U[i])
            if i>=2:z=sub(z,U[i-2])
            low.append(add(v,mul(T[-1],z)))
            if i<j-1:
                v=mul(U[i-1],T[-1]) if i else []
                high.append(sub(v,mul(U[-1],T[i])))
        for A,B in [(low,U),(high,tab[j-2])]:
            if not A:continue
            assert A[-1][0]>0 and min(A[-1])>=0
            for u,v in zip(A,B):
                assert mul(u,shift(B[-1],1))==mul(A[-1],shift(v,1))

def hermite_basis(m):
    """Weights for f(a^2) and f'(a^2)/(1/(2a))=2a f'(a^2)."""
    nodes=list(range(m%2,m+1,2))
    d=product([[-a*a,1] for a in nodes for _ in range(1 if a==0 else 2)])
    terms=[]
    for a in nodes:
        t=a*a
        p=divexact(d,[-t,1])
        if not a:
            terms.append((a,False,scale(p,F(1,at(p,t)))))
            continue
        v=divexact(p,[-t,1])
        c=at(v,t)
        cp=at([i*x for i,x in enumerate(v)][1:],t)
        terms.append((a,False,sub(scale(v,F(1,c)),scale(p,F(cp,c*c)))))
        terms.append((a,True,scale(p,F(1,2*a*c))))
    L=lcm(*(v.denominator for _,_,poly in terms for v in poly))
    return L,[(a,flag,[int(y*L) for y in poly]) for a,flag,poly in terms]

def hermite(m):
    """Multiply by L * prod_{i=0}^{m-1}(R-i)^2(N+i+1)^2, R=r+m, N=R+b."""
    L,terms=hermite_basis(m)
    mat=[[[] for _ in range(m+1)] for _ in range(2*m+1)]
    def factors(vals,deriv,a):
        g=product([[i,1] for i in vals])
        if not deriv:return g
        f=[]
        for i in range(1-a,a+1):
            f=add(f,divexact(g,[i,1]))
        return f
    for a,deriv,v in terms:
        u=[-i for i in range(m)]*2
        w=[i+1 for i in range(m)]*2
        for i in range(a):
            u.remove(-i)
            u.append(i+1)
            w.remove(i+1)
            w.append(-i)
        for flag in ([1,-1] if deriv else [0]):
            A=shift(factors(u,flag==1,a),m)
            B=shift(factors(w,flag==-1,a),m)
            for b in range(len(B)):
                q=mul(A,[comb(i,b)*B[i] for i in range(b,len(B))])
                for j,c in enumerate(v):mat[b][j]=add(mat[b][j],scale(q,c*(-1 if flag==-1 else 1)))
    return L,mat

def make_steps(m,tab):
    P=[None]
    for j in range(1,m+1):
        T=tab[j]
        p=[[] for _ in range(j+1)]
        for i,v in enumerate(T):
            for h,u in enumerate(T):
                if v and u:p[(i+h)//2]=add(p[(i+h)//2],mul(v,u))
        x=[j*j,2*j,1]
        c=evaluate_s(p,x)
        assert c[0]>0 and min(c)>=0
        P.append((x,p,c))
    return P

def evaluate_s(T,x):
    v=[]
    for p in T[::-1]:v=add(mul(x,v),p)
    return v

def reduce_stage(H,steps):
    # At entry H_j(s) is scaled by positive factors of previous steps.
    # The coefficient [s^j] is the same scaling of E_{j+1}.
    n=len(H)-1
    edge=[None]*(n+1)
    for j in range(n,0,-1):
        x,p,c=steps[j]
        A=evaluate_s(H,x)
        D=[sub(mul(A,v),mul(c,y)) for v,y in zip(p,H)]
        # Divide by s-x. The quotient is a new positively scaled H_{j-1}.
        q=[None]*j
        g=[]
        for i in range(j,0,-1):
            g=add(D[i],mul(x,g))
            q[i-1]=g
        assert add(D[0],mul(x,q[0]))==[]
        edge[j]=q[-1]
        H=q
    return edge

def prove(a):
    # Proof on nonnegative integer r. A negative unshifted coefficient
    # is compatible with nonnegativity after a shift and finite prefix.
    if not a:return (0,0)
    for i in range(17):
        q=shift(a,i) if i else a
        if min(q)>=0:
            return (i,sum(v>0 for v in q)+sum(at(a,h)>0 for h in range(i)))
        if q[0]<0:raise ArithmeticError(('negative section at r',i))
    raise ArithmeticError('requires another proof')
def digest(p):
    # Avoid decimal digit limits and dependence on interpreter hash seeds.
    return hashlib.sha256(repr(p).encode('ascii')).hexdigest()
def single(m,consumer=None):
    tab=directions(m)
    verify_directions(m,tab)
    steps=make_steps(m,tab)
    L,mat=hermite(m)
    rows=[reduce_stage(h,steps) for h in mat]
    shifted=[]
    count=0
    for j in range(1,m+1):
        for b,row in enumerate(rows):
            base,num=prove(row[j])
            if base:shifted.append([j,b,base])
            count+=num
        assert rows[0][j][0]>0
    tails=[]
    for k in range(1,m):
        edges=reduce_stage([[1]]+[[] for _ in range(k)],steps)
        for j in range(1,k+1):
            q=edges[j] if min(edges[j])>=0 else shift(edges[j],m+1-k)
            assert min(q)>=0 and at(edges[j],m+1-k)>0
        tails.append(edges)
    if consumer:consumer(m,tab,L,mat,steps,rows,tails)
    record=dict(m=m,degree_bounds=[max(len(row[j]) for row in rows)-1 for j in range(1,m+1)],
        base_changes_j_b_degree_r_shift=shifted,positive_terms_and_prefix_values=count,
        tails=len(tails),hermite_multiplier=L,directions_sha256=digest(tab),edges_sha256=digest(rows),
        short_stages_sha256=digest(tails))
    print('certified',m,'positive',count,'changes',shifted,'max degree',max(record['degree_bounds']),flush=True)
    return record

def run(limit,consumer=None):
    return dict(passed=True,domain='integers m=1..limit, N>=m+1, 1<=k<=N',limit=limit,
                records=[single(m,consumer) for m in range(1,limit+1)])
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    result=run(int(sys.argv[1]) if len(sys.argv)>1 else 12)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')

"""Deterministic Pauli tables. No dependency other than Python 3.10+."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
import json, argparse

def rank(G,S):
    basis={}
    for col in S:
        y=[row[col] for row in G]
        for i,b in enumerate(basis.get(j) for j in range(len(G))):
            if not y[i]: continue
            if b is None:
                basis[i]=[x*y[i]%3 for x in y]
                break
            y=[(x-y[i]*t)%3 for x,t in zip(y,b)]
    return len(basis)

def rows(G,n):
    for z in product(range(3),repeat=len(G)):
        yield ''.join('XYZ'[sum(x*row[i] for x,row in zip(z,G))%3] for i in range(n))

def ladder(n,w,delta):
    # One rank-completion trial per remaining support. Contributions with
    # selected columns already dependent vanish. Objective scaled by 3^w.
    assert 0<=w<=n and 0<delta<1
    bad=set(combinations(range(n),w))
    N=len(bad)
    blocks=[]
    probs=[Q(1)]
    for i in range(1,w+1): probs.append(probs[-1]*(1-Q(1,3**i)))
    while len(bad)>delta*N:
        G=[[] for _ in range(w)]
        for i in range(n):
            best=-1
            for col in product(range(3),repeat=w):
                H=[r+[x] for r,x in zip(G,col)]
                score=0
                for S in bad:
                    A=[j for j in S if j<=i]
                    if rank(H,A)==len(A): score+=probs[w-len(A)]
                if score>best:
                    best=score
                    choice=H
            G=choice
        prev=len(bad)
        bad={S for S in bad if rank(G,S)<w}
        assert 2*len(bad)<prev
        blocks.append(G)
    return blocks,len(bad)

def systematic(n,w,m):
    # G = [I|R]. For the dual use H=[-R^T|I] with coordinates exchanged.
    assert 0<=w<=m<=n
    d=min(m,n-m)
    target=w if d==m else n-w
    R=[[None]*(n-d) for _ in range(d)]
    def score():
        # 3^n times the expected sum of binomial coefficients; the zero
        # message term can be discarded. Either orientation gives same ordering.
        v=0
        for z in product(range(3),repeat=d):
            if not any(z): continue
            a=z.count(0)
            u=0
            for col in zip(*R):
                if any(b and x is None for b,x in zip(z,col)): u+=1
                elif sum(b*(x or 0) for b,x in zip(z,col))%3==0: a+=1
            v+=sum(comb(a,target-i)*comb(u,i)*3**(n-i)
                   for i in range(min(u,target)+1))
        return v
    for i in range(d):
        for j in range(n-d):
            scores=[]
            for b in range(3):
                R[i][j]=b
                scores.append(score())
            R[i][j]=scores.index(min(scores))
    if d!=m:
        R=[[(-R[j][i])%3 for j in range(d)] for i in range(m)]
    return [[int(i==j) for j in range(m)]+R[i] for i in range(m)]

def one(n,w,m,expand=False,check=False):
    G=systematic(n,w,m)
    N=comb(n,w)
    bound=sum(comb(m,w-j)*comb(n-m,j)*(1-Q(1,3**j))
              for j in range(min(n-m,w)+1))/(2*N*3**(m-w))
    out=dict(n=n,w=w,m=m,bad_bound=str(bound),G=G,size=3**m)
    if check:
        data=[]
        for j in range(w+1):
            d=[j-rank(G,S) for S in combinations(range(n),j)]
            bad=sum(i>0 for i in d)
            P=Q(sum(3**i-1 for i in d),2*len(d))
            miss=sum(1-Q(1,3**i) for i in d)/len(d)
            assert miss<=2*P/3 and Q(bad,len(d))<=P<=bound
            if w: assert P<=Q(j,w)*bound
            data.append(dict(j=j,N=len(d),bad=bad,P=str(P),miss=str(miss)))
        out['layers']=data
    if expand: out['settings']=list(rows(G,n))
    return out

def multi(n,w,delta,expand=False):
    blocks,bad=ladder(n,w,delta)
    out=dict(n=n,w=w,delta=str(delta),blocks=blocks,uncovered_supports_at_most=bad,
             N=comb(n,w),budget=len(blocks)*3**w)
    if expand:
        table=sorted(set(v for G in blocks for v in rows(G,n)))
        out['settings']=table
        actual=[]
        for j in range(w+1):
            sizes=[len({tuple(v[i] for i in S) for v in table})
                   for S in combinations(range(n),j)]
            assert sum(v<3**j for v in sizes)<=delta*len(sizes)
            actual.append([j,sum(v<3**j for v in sizes),sum(3**j-v for v in sizes)])
        out['j_bad_missing']=actual
    return out

def examples():
    return dict(single=[one(n,w,m,False,True) for n,w,m in
                  [(0,0,0),(4,0,0),(5,5,5),(7,3,3),(8,5,5),(10,4,5),(12,7,8),(16,12,13)]],
                multi=[multi(n,w,Q(1,den),True) for n,w,den in
                  [(0,0,3),(4,1,10),(6,2,10),(7,3,10),(8,3,100),(8,4,1000)]])
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('numbers',type=int,nargs='*')
    parser.add_argument('--delta',type=Q)
    parser.add_argument('--expand',action='store_true')
    parser.add_argument('--check',action='store_true')
    p=parser.parse_args()
    if not p.numbers and p.delta is None: out=examples()
    elif p.delta is None and len(p.numbers)==3 and 0<=p.numbers[1]<=p.numbers[2]<=p.numbers[0]:
        out=one(*p.numbers,p.expand,p.check)
    elif p.delta is not None and 0<p.delta<1 and len(p.numbers)==2 and 0<=p.numbers[1]<=p.numbers[0]:
        out=multi(*p.numbers,p.delta,p.expand)
    else: parser.error('Give n w m with 0<=w<=m<=n, or n w --delta 1/10.')
    print(json.dumps(out,indent=2))

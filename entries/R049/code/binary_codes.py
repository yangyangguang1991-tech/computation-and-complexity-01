"""Exact optimal binary erasure designs for M=5,6. All probabilities rational."""
from fractions import Fraction as Q
from math import comb
from collections import Counter
import argparse,json

BASE={5:(3,5,6,7,9,10,11,12,13,14),6:(7,11,13,14,19,21,22,25,26,28)}
# Digits index BASE, from 0. Minus removes one column. 'a' is 30.
EXTRA={5:('','0','012-3','014','0149','01245','012457','0124589','00124589','012345678'),
       6:('','0','01','015','0157','01457','012457','012457a','01234567','012345678')}
def codes(M,n):
    if M not in BASE or n<3: raise ValueError("M=5 or 6 and n>=3 are required")
    t,r=divmod(n,10)
    base=BASE[M]
    for label,e in ([('A',EXTRA[M][r]),('B','0123457')] if (M,r)==(6,7) else [('C',EXTRA[M][r])]):
        C=Counter({c:t for c in base})
        step=1
        for i in e:
            if i=='-':step=-1;continue
            C[30 if i=='a' else base[int(i)]]+=step
        assert min(C.values())>=0 and sum(C.values())==n
        yield label,+C

def profile(M,C):
    h=[Counter() for _ in range(M+1)]
    for S in range(1,1<<M):
        y=sum(v for c,v in C.items() if S&c in (0,S))
        h[S.bit_count()][y]+=1
    return h

def error_terms(M,C):
    n=sum(C.values())
    P=Counter()
    for i,row in enumerate(profile(M,C)):
        if i>=2:
            for u,v in row.items():P[n-u]+=(-1)**i*v
    assert P[0]==0 and sum(P.values())==M-1
    return {k:v for k,v in sorted(P.items()) if v}

def solve(M,n,eps,expand=False,by_layer=False):
    if not 0<=eps<=1:raise ValueError('epsilon must belong to [0,1]')
    data={}
    vals={}
    for label,C in codes(M,n):
        poly=error_terms(M,C)
        p=sum(a*eps**e for e,a in poly.items())/M
        vals[label]=p
        item={'column_multiplicities':dict(sorted(C.items())),'M_times_error':poly,'error':str(p)}
        if expand:
            item['codewords']=[''.join(str(c>>i&1)*v for c,v in sorted(C.items()))
                               for i in reversed(range(M))]
        if by_layer:
            item['total_lost_messages']=[sum(a*comb(n-e,j) for e,a in poly.items())
                                         for j in range(n+1)]
        data[label]=item
    return dict(M=M,n=n,epsilon=str(eps),best_listed=[k for k in vals if vals[k]==min(vals.values())],
                error=str(min(vals.values())),designs=data)

def transition(t):
    # The smaller root in epsilon between 2/3 and 1; h(1)=0 is excluded.
    def sign(e):
        x=1/e
        return 1-2*x**t+(3-2*x)*x**(4*t+2)
    a,b=Q(2,3),Q(1)
    for _ in range(60):
        p=(a+b)/2
        if sign(p)>0:b=p
        else:a=p
    assert sign(a)<=0 and sign(b)>0
    return dict(t=t,n=t*10+7,lo=str(a),hi=str(b),floor12=int(a*10**12))
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('args',nargs='*')
    parser.add_argument('--expand',action='store_true')
    parser.add_argument('--layers',action='store_true')
    opt=parser.parse_args()
    if not opt.args:
        obj=dict(cases=[solve(M,n,Q(3,4),True,True) for M in [5,6] for n in range(3,30)],
                 switches=[transition(t) for t in [1,2,3,4,5,8,10]])
    elif len(opt.args)==3:
        M,n,p=opt.args
        obj=solve(int(M),int(n),Q(p),opt.expand,opt.layers)
    else:parser.error("Give M n epsilon, e.g. 6 17 3/4")
    print(json.dumps(obj,indent=2))

"""Locate integer windows by exact volume and Gaussian binomial plus decimal logarithms.
These compute theorem parameters, not finite-n success probabilities.
"""
from math import comb,prod
from decimal import Decimal as D, localcontext
import json
from pathlib import Path
def locate(q,nu,s,r,bits):
    with localcontext() as ctx:
        ctx.prec=bits
        N=q**r
        cache={}
        def log_size(a):
            if a not in cache:
                den=prod(q**r-q**i for i in range(r))
                g,rem=divmod(prod(q**a-q**i for i in range(r)),den)
                assert rem==0
                shift=max(g.bit_length()-520,0)
                cache[a]=D(g>>shift).ln()+shift*D(2).ln()
            return cache[a]
        def parameters(n):
            volume=sum(comb(n,k)*nu**k for k in range(1,s+1))
            a=0
            # ceil(2 log_q volume), including exact powers
            p=1
            while p<volume*volume:a+=1;p*=q
            if a<r:return None
            if volume<N:return None
            lam=D(volume)/N;mu=D((N-1)//(q-1))*(-lam).exp()
            return log_size(a)-lam/(q-1)-mu,a,volume,lam,mu
        a,b=s,2*s
        while (v:=parameters(b)) is None or v[0]<0:
            b*=2
            assert b.bit_length()<2*r
        while b-a>1:
            mid=(b+a)//2;v=parameters(mid)
            if v is None or v[0]<0:a=mid
            else:b=mid
        lo=parameters(a);hi=parameters(b)
        assert lo[0]<0<=hi[0] and lo[1]==hi[1]
        _,seed,volume,lam,mu=hi
        L=D(volume).ln()
        assert int((L-L.ln())/D(q).ln()+D('0.5'))==r
        def fmt(x):return f'{x:.7E}'
        return dict(q=q,nu=nu,s=s,r=r,a=seed,n=str(b),lambda_n=fmt(lam),mu=fmt(mu),
                    previous_log_theta=fmt(lo[0]),log_theta=fmt(hi[0]))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    rows=[]
    for args in [(2,1,6,128),(2,3,6,128),(2,1,6,256),(2,3,6,256),(3,8,2,72),(2,3,6,512)]:
        a=locate(*args,88)
        assert a==locate(*args,124)
        print(a);rows.append(a)
    Path(__file__).with_suffix('.json').write_text(json.dumps(rows,indent=1)+'\n',encoding='utf8')

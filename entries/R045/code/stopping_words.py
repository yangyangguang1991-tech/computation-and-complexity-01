"""Full-word audit: the previous divisor certificate, plus independent count checks for each label."""
from collections import Counter
import sys,json
from math import prod
from array import array
from hashlib import sha256
from pathlib import Path
from stopping_profiles import expand,symbol
from period_divisors import Certificate
from decoder_decoder import query


def check(m):
    ex=expand(m)
    n=m['n']
    cert=Certificate(m['q'],ex['words'])
    assert not cert.reason
    digest=sha256()
    zeros=owners=0
    for j,w in enumerate(ex['words']):
        a=array('I',w)
        assert a.itemsize==4
        if sys.byteorder!='little':
            a.byteswap()
        digest.update(a)
        for t in (-2*n-5,-1,0,n+17):
            assert symbol(m,j,t)==w[t%n]
        for p,row in m['pi'].items():
            p=int(p)
            h=1
            for owner in row:
                bins=Counter((v,t%(p*h)) for t,v in enumerate(w))
                values=set()
                for (v,r),k in bins.items():
                    if bins[v,(r+h)%(p*h)]!=k:
                        values.add(v)
                if owner==j:
                    assert len(values)==m['q'][j]
                    owners+=len(values)
                else:
                    assert not values
                    zeros+=m['q'][j]
                h*=p
    sample=[]
    for i in range(13):
        time=17*i*i-n-19
        phases=[(-1)**j*(i**3+83*j*j+2*n+191) for j in range(len(m['q']))]
        ys=[w[(time+phase)%n] for w,phase in zip(ex['words'],phases)]
        res=query(cert,phases,ys)
        assert res['modulus']==m['stop'] and res['residue']==time%m['stop']
        sample.append(res['residue'])
    return dict(n=n,d=m['stop'],q=m['q'],digest=digest.hexdigest(),nonzero=owners,zero=zeros,queries=sample)


if __name__=='__main__':
    cases=json.loads(Path('stopping_profiles.json').read_text(encoding='utf-8-sig'))['examples']
    rows=[check(m) for m in cases]
    print(json.dumps(dict(rows=rows,checks=sum(x['zero']+x['nonzero'] for x in rows),
                          queries=sum(len(x['queries']) for x in rows)),separators=(',',':')))

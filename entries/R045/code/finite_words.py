"""Evaluate compact clocks with signed phases. Certify small examples with the older decoder."""
from array import array
from hashlib import sha256
from math import prod
from pathlib import Path
import json
import sys
from finite_profiles import symbol, expand
from period_divisors import Certificate
from decoder_decoder import query


def main():
    data=json.loads(Path('finite_profiles.json').read_text(encoding='utf-8-sig'))
    rows=[]
    for m in data['examples']:
        n=prod(m['q'])
        dig=sha256()
        samples=[]
        for j,x in enumerate(m['q']):
            w=array('I',(symbol(m,j,t) for t in range(n)))
            assert w.itemsize==4 and min(w)==0 and max(w)==x-1 and len(set(w))==x
            for t in [-n-1,-107,-1,0,n,n+13]:
                assert symbol(m,j,t)==w[t%n]
            if sys.byteorder=='big':
                w.byteswap()
            dig.update(w)
        if n<=60060:
            ex=expand(m)
            cert=Certificate(m['q'],ex['words'])
            assert not cert.reason
            for j in range(9):
                a=[(j*i+5)**3-2*n for i in range(len(m['q']))]
                t=(n+1)*j*j*17-311
                y=[symbol(m,i,t+h) for i,h in enumerate(a)]
                res=query(cert,a,y)
                assert (res['modulus'],res['residue'])==(m['d'],t%m['d'])
                samples.append(dict(time=t,residue=t%m['d'],modulus=res['modulus'],steps=len(res['trace'])))
        rows.append(dict(q=m['q'],n=n,d=m['d'],sha256=dig.hexdigest(),queries=samples))
    return rows

if __name__=='__main__':
    print(json.dumps(main(),separators=(',',':')))

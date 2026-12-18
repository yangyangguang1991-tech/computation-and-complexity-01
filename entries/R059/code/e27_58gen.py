from e27_58check import *
import numpy as np, scipy.optimize as so
from math import lcm
from fractions import Fraction
from json import dumps
R=np.array(list(constraints()))
data={}
for q,v in targets():
    p=so.linprog(-np.array(v),R[:,:-1],R[:,-1])
    assert p.success and abs(-p.fun-np.array(v)@m0)<1e-6,q
    w={i:Fraction(-float(x)).limit_denominator(10**6) for i,x in enumerate(p.ineqlin.marginals) if x<-1e-8}
    l=lcm(*(u.denominator for u in w.values()))
    data[q]=[l,*[t for i,u in w.items() for t in (i,int(u*l))]]
result=verify(data)
print(result)
Path('work/e27_58dual.json').write_text(dumps(data,separators=(',',':')),encoding='utf8')
Path('work/e27_58results.json').write_text(dumps(result,indent=2)+'\n',encoding='utf8')

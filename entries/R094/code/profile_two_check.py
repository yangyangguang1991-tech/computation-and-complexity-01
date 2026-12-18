"""Exact coefficient certificates for the fixed small degrees in profile_two.md.

Run with Python 3.10+ and --write to regenerate the adjacent JSON.
"""
from fractions import Fraction as F
from math import gcd, lcm
from pathlib import Path
import json
import sys


def add(a,b):
    return [x+y for x,y in zip(a+[0]*max(0,len(b)-len(a)),
                               b+[0]*max(0,len(a)-len(b)))]


def mul(a,b):
    out=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j]+=x*y
    return out


def primitive(a):
    den=lcm(*(x.denominator for x in a))
    z=[int(x*den) for x in a]
    g=gcd(*z)
    while z and not z[-1]:
        z.pop()
    return [x//g for x in z]


def cert(d,shift):
    X=F((3*d+4)*(d*d-1),12*d)-shift
    x=[F(d*d,4),F(1,4)] # x=z^2, variable y=4z^2-d^2
    den=[F(1)]
    num=[F(-1)]
    for j in range(d%2==0,d,2):
        h2=F(j*j,4)
        D=add(mul([d],x),[X+h2])
        if not j:
            L,V=D,x
        else:
            L=add(mul(D,D),mul([-4*h2],add(mul([d+1],x),[X])))
            V=mul([2],mul(x,D))
        if min(L)<=0:
            raise ArithmeticError((d,L))
        num=add(mul(num,L),mul(den,V))
        den=mul(den,L)
    return primitive(num)


if __name__=="__main__":
    result={d:dict(X0=cert(d,F(0)), X1=cert(d,F(1,2 if d<=5 else 4))) for d in range(2,8)}
    ok=all(max(pair["X0"])<0 and min(pair["X1"])>0 for pair in result.values())
    text=json.dumps(dict(passed=ok,primitive_numerators=result,
          order="ascending powers of 4z^2-d^2",domain="2<=d<=7, 2z>=d"),indent=2)
    print(text)
    if ok and "--write" in sys.argv:
        Path(__file__).with_suffix(".json").write_text(text+"\n",encoding="utf-8")

"""Construct two explicit calendars for any attainable terminal modulus."""
from argparse import ArgumentParser
from itertools import product
from math import gcd, prod
from digits_periods import blocks
import json


def base_masks(n):
    axes = blocks(n)
    if not axes:
        raise ValueError("no stalled mask pair at this residual period")
    lengths = [u*v for u,v in axes]
    core = prod(lengths)
    basis = [(core//a)*pow(core//a, -1, a) for a in lengths]
    assert all(gcd(lengths[j],core//lengths[j])==1 for j in range(3))
    def crt(z):
        return sum(x*c for x,c in zip(z,basis)) % core
    steps, sizes = zip(*axes)
    high = []
    for index in product(*(range(s) for s in sizes)):
        z = [u*j for u,j in zip(steps,index)]
        for a in range(3):
            if index[(a+1)%3]==0 and index[(a+2)%3]==1:
                z[a]+=1
        high.append(crt(z))
    left = sorted(h+t for h in high for t in range(0,n,core))
    right = sorted(crt(z) for z in product(*(range(u) for u in steps)))
    assert len(left)*len(right)==n and gcd(n,*left)==gcd(n,*right)==1
    return left,right


def make(n,d=1):
    if type(n) is not int or type(d) is not int or n<=0 or d<=0 or n%d:
        raise ValueError("need a positive period and a positive divisor")
    r = n//d
    left,right = base_masks(r) if r>1 else ([0],[0])
    a,b = [-1]*n,[-1]*n
    for i,x in enumerate(left):
        for j,y in enumerate(right):
            offset = d*((x+y)%r)
            for h in range(d):
                assert a[offset+h]==-1
                a[offset+h] = j*d+h
                b[offset+h] = i
    phases = [-17,23]
    t = (31*n//73) % n
    return dict(period=n, stop=d, residual=r, blocks=blocks(r), left=left,right=right,
                alphabets=[len(right)*d,len(left)], words=[a,b], phases=phases,
                settings=[a[(t+phases[0])%n],b[(t+phases[1])%n]])


def fixtures():
    return [make(n,d) for n,d in [(1,1),(900,1),(1260,1),(2520,1),(4620,1),
                                   (30030,1),(27720,6),(2310,2310)]]


if __name__=="__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("n",type=int,nargs="?")
    cli.add_argument("d",type=int,nargs="?",default=1)
    args = cli.parse_args()
    print(json.dumps(fixtures() if args.n is None else make(args.n,args.d),separators=(",",":")))

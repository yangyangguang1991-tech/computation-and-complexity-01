"""Switch three disjoint coordinate lines, then lift to any multiple of the square."""
from argparse import ArgumentParser
from itertools import product
from math import prod
import json


def prime(n):
    d = 2
    while d*d <= n:
        if n % d == 0:
            return False
        d += 1
    return n >= 2


def factor_pair(p, q, r, multiplier=1):
    primes = (p,q,r)
    if (any(type(x) is not int or not prime(x) for x in primes)
            or len(set(primes)) != 3 or type(multiplier) is not int or multiplier < 1):
        raise ValueError("use three distinct primes and a positive integer multiplier")
    base = prod(primes)**2
    basis = []
    for s in primes:
        cofactor = base // (s*s)
        basis.append(cofactor * pow(cofactor,-1,s*s) % base)

    def crt(digits):
        return sum(x*b for x,b in zip(digits,basis)) % base

    high, box = [], []
    for i,j,k in product(range(p),range(q),range(r)):
        point = [p*i,q*j,r*k]
        if j == 0 and k == 1:
            point[0] += 1
        elif k == 0 and i == 1:
            point[1] += 1
        elif i == 0 and j == 1:
            point[2] += 1
        high.append(crt(point))
        box.append(crt([i,j,k]))
    left = [h+t*base for t in range(multiplier) for h in high]
    return base*multiplier, sorted(left), sorted(box)


def calendars(n, left, right):
    if len(left)*len(right) != n:
        raise ValueError("incorrect factor sizes")
    words = [[None]*n,[None]*n]
    for i,x in enumerate(left):
        for j,y in enumerate(right):
            t = (x+y) % n
            if words[0][t] is not None:
                raise ValueError("sum has two representations")
            words[0][t], words[1][t] = j,i
    return {"alphabets":[len(right),len(left)], "words":words}


def generate(p,q,r,multiplier=1):
    n,left,right = factor_pair(p,q,r,multiplier)
    result = calendars(n,left,right)
    result.update(horizon=n,primes=[p,q,r],multiplier=multiplier,
                  left=left,right=right,phases=[0,0],settings=[0,0])
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("primes", nargs="*", type=int, help="p q r, default 2 3 5")
    parser.add_argument("--multiplier", type=int, default=1)
    args = parser.parse_args()
    if len(args.primes) not in (0,3):
        parser.error("supply three primes together")
    print(json.dumps(generate(*(args.primes or [2,3,5]), args.multiplier),sort_keys=True))

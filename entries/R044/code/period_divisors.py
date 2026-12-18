"""Exact arbitrary-phase coverage certificates and a digit decoder for two-prime horizons."""
from collections import Counter
from math import gcd, prod
from pathlib import Path
import json
import sys


def factors(n):
    found={}
    p=2
    while p*p<=n:
        while n%p==0:
            found[p]=found.get(p,0)+1
            n//=p
        p=3 if p==2 else p+2
    if n>1:
        found[n]=1
    return found


def divisors(n):
    vals=[1]
    for p,a in factors(n).items():
        vals=[v*p**j for v in vals for j in range(a+1)]
    return sorted(vals)


def primitive(word):
    """The prefix function locates an exact period even for a redundantly supplied word."""
    prefix=[0]*len(word)
    for i in range(1,len(word)):
        j=prefix[i-1]
        while j and word[i]!=word[j]:
            j=prefix[j-1]
        if word[i]==word[j]:
            j+=1
        prefix[i]=j
    t=len(word)-prefix[-1]
    return word[:t] if len(word)%t==0 else word


def inventory(word):
    n=len(word)
    ds=divisors(n)
    totals={}
    symbols={}
    for d in ds:
        cnt=Counter((i%d,y) for i,y in enumerate(word))
        totals[d]=sum(v*v for v in cnt.values())
        symbols[d]=set(cnt)
    # For equal symbols, totals[d] counts ordered pairs with d dividing their difference.
    # Subtract strict multiples to obtain exact gcd classes, including diagonal pairs at n.
    exact={}
    for d in reversed(ds):
        exact[d]=totals[d]-sum(number for multiple,number in exact.items() if multiple%d==0)
        assert exact[d]>=0
    return exact,symbols


class Certificate:
    def __init__(self,alphabets,words):
        if len(alphabets)!=len(words) or any(type(q) is not int or q<1 for q in alphabets):
            raise ValueError("provide one positive alphabet size per word")
        self.alphabets=list(alphabets)
        self.words=[]
        for q,w in zip(alphabets,words):
            if not w or any(type(x) is not int or not 0<=x<q for x in w):
                raise ValueError("a word is empty or has a symbol outside its declared alphabet")
            self.words.append(primitive(list(w)))
        self.sizes=[len(w) for w in self.words]
        self.deadline=prod(alphabets)
        self.primes=list(factors(self.deadline))
        self.owners={}
        self.tables=[]
        self.missing=[]
        self.reason=None
        if any(self.deadline%s for s in self.sizes):
            self.reason="a primitive period does not divide the tight deadline"
            return
        profiles=[]
        for w in self.words:
            profile,lookups=inventory(w)
            profiles.append(profile)
            self.tables.append(lookups)
        for d in divisors(self.deadline)[:-1]:
            candidates=[i for i,s in enumerate(self.sizes) if profiles[i][gcd(d,s)]==0]
            if candidates:
                self.owners[d]=candidates[0]
            else:
                self.missing.append(d)
        if self.missing:
            self.reason="an exact gcd class has no separating site"

    def describe(self):
        out={"feasible":self.reason is None,"deadline":self.deadline,"primitive_periods":self.sizes}
        if self.reason is None:
            out["owners"]=self.owners
        else:
            out.update(reason=self.reason,uncovered_divisors=self.missing)
        return out

    def decode(self,phases,settings):
        if self.reason is not None or len(self.primes)>2:
            raise ValueError("digit decoding requires a certified horizon with at most two prime factors")
        if len(phases)!=len(self.words) or any(type(t) is not int for t in phases):
            raise ValueError("one integer phase per site is required")
        if (len(settings)!=len(self.words) or
            any(type(y) is not int or not 0<=y<q for y,q in zip(settings,self.alphabets))):
            raise ValueError("provide one valid setting per site")
        t,m=0,1
        trace=[]
        while m<self.deadline:
            i=self.owners[m]
            for p in self.primes:
                new=m*p
                if self.deadline%new:
                    continue
                d=gcd(self.sizes[i],new)
                choices=[h for h in range(p)
                         if ((t+phases[i]+m*h)%d,settings[i]) in self.tables[i][d]]
                if len(choices)==1:
                    digit=choices[0]
                    trace.append({"from":m,"site":i,"prime":p,"digit":digit})
                    t+=m*digit
                    m=new
                    break
            else:
                raise ArithmeticError("no forced digit in a certified nonempty fiber")
        return t,trace


def run(data):
    proof=Certificate(data['alphabets'],data['words'])
    out=proof.describe()
    if 'settings' in data and out['feasible']:
        t,trace=proof.decode(data['phases'],data['settings'])
        out.update(time_mod_deadline=t,trace=trace)
    return out


def examples():
    from cyclic_clocks import clocks
    old=list(clocks().values())
    queries=[[0]*4,[0,17,19,-3]]
    useful=[]
    for offsets in queries:
        settings=[w[(1013+s)%len(w)] for w,s in zip(old,offsets)]
        useful.append(run({"alphabets":[6]*4,"words":old,"phases":offsets,"settings":settings}))
    bad=run({"alphabets":[2,3],"words":[[0,0,0,1,1,1],[0,0,1,1,2,2]]})
    return {"six_setting_queries":useful,"rejected_pair":bad}


if __name__=='__main__':
    result=run(json.loads(Path(sys.argv[1]).read_text(encoding='utf-8-sig'))) if len(sys.argv)>1 else examples()
    print(json.dumps(result,sort_keys=True,indent=2))

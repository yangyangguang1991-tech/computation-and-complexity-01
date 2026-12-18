"""Numerical regression for note 70. Python 3.10+, standard library only.

Run python -B transcript_check.py to print JSON, or add --write to refresh
the adjacent transcript_check.json file. No random inputs are read externally.
"""
from collections import Counter
from itertools import product
from math import exp, log, sqrt, fsum, lgamma
from pathlib import Path
from random import Random
import json
import sys


RNG = Random(709181)
counts = Counter()
errors = {}


def check(name, actual, expected, tol=2e-10):
    err = abs(actual - expected)
    counts[name] += 1
    errors[name] = max(errors.get(name, 0), err)
    if not err <= tol:
        raise ArithmeticError((name, actual, expected))


def norm(v):
    s = fsum(v)
    return [x / s for x in v]


def g(b, t):
    return ((1+b)**(1-t) + (1-b)**(1-t))/2 if b < 1 else 2**(-t)


def value(m, a, t):
    if not m:
        return 2**(-t)*g(a, t)
    r = 1/(1-t)
    return ((g(a, t)**r + g(1, t)**r)/2)**(1/r)


def group(m, a, t):
    # Retain only common support. Each group has a constant likelihood ratio.
    if not m:
        return [.25, .25], [(1+a)/2, (1-a)/2]
    r = 1/(1-t)
    x = 1/(1+(g(1,t)/g(a,t))**r)
    return [x/2, x/2, (1-x)/2], [(1+a)/4, (1-a)/4, .5]


def coeff(p, q, t):
    return fsum(u**t*v**(1-t) for u,v in zip(p,q) if u*v > 0)


def envelope_slope(m, a, t):
    p,q = group(m,a,t)
    return fsum(x**t*y**(1-t)*log(x/y) for x,y in zip(p,q) if x*y > 0)


def minimizer(m, a):
    if not m and envelope_slope(m,a,1) <= 0:
        return 1.
    lo,hi = 0.,1.
    for _ in range(60):
        t = (lo+hi)/2
        if envelope_slope(m,a,t) <= 0:
            lo = t
        else:
            hi = t
    return lo


def low_depth(a,t,m):
    labels = [(1,a),(-a,1),(-1,-a),(a,-1)]
    weights = norm([g(abs(y),t)**(1/(1-t)) if m else 1 for _,y in labels])
    p,q = [],[]
    for i,j in product((-1,1),repeat=2):
        p0 = [w*(1+x*i if m else 1)/4 for (x,y),w in zip(labels,weights)]
        q0 = [(1+i*x)*(1+j*y)/16 for x,y in labels]
        check("input_mass",sum(p0),.25)
        check("input_mass",sum(q0),.25)
        p.extend(p0)
        q.extend(q0)
    h = coeff(p,q,t)
    check("closed_forms",h,value(m,a,t))
    check("likelihood_groups",h,coeff(*group(m,a,t),t))
    if t == .5 and m:
        check("order_half",h*h,(2+sqrt(1-a*a))/4)


def n_counts(k,d):
    if d == 1:
        yield (k,)
        return
    for i in range(k+1):
        for tail in n_counts(k-i,d-1):
            yield (i,)+tail


def checked_overlap(p,q,t,k):
    h = coeff(p,q,t)
    z = [u**t*v**(1-t)/h for u,v in zip(p,q)]
    check("tilt_mass",sum(z),1.)
    ell = [log(u/v) for u,v in zip(p,q)]
    rows = []
    tilt = []
    for n in n_counts(k,len(p)):
        cnt = lgamma(k+1) - sum(lgamma(i+1) for i in n)
        def ln_mass(w):
            return cnt + sum(i*log(u) for i,u in zip(n,w))
        rows.append(exp(min(ln_mass(p),ln_mass(q))))
        s = sum(i*e for i,e in zip(n,ell))
        tilt.append(exp(ln_mass(z)-max(t*s,-(1-t)*s)))
    counts["types"] += len(rows)
    ratio = fsum(rows)/h**k
    check("normalized_overlap_identity",ratio,fsum(tilt))
    if not 0 < ratio <= 1+1e-10:
        raise ArithmeticError(ratio)
    return ratio


def tree(a,t):
    # Two correlated coordinates within each party, Alice-Bob-Alice.
    # Two transcripts per label, every label represented.
    signs = list(product((-1,1), repeat=2))
    inputs = list(product(signs,repeat=2))
    labels = [(1,a),(-a,1),(-1,-a),(a,-1)]
    records = []
    local = {}
    for h in product(range(4),range(4),range(2)):
        probs = []
        for A,B in inputs:
            mass = 1/16
            for u,bit in enumerate(h):
                key = (h[:u],(B if u == 1 else A))
                if key not in local:
                    local[key] = norm([RNG.random()+.02 for _ in range(2 if u==2 else 4)])
                mass *= local[key][bit]
            probs.append(mass)
        r = []
        for A,B in inputs:
            v = 1.
            for i in range(2):
                x,y = labels[h[i]]
                v *= (1+x*A[i])*(1+y*B[i])/4
            r.append(v)
        check("posterior_mass",sum(r),1.)
        # h's contribution is homogeneous in the unnormalized actual block.
        score = coeff(probs,r,t)**(1/t)
        records.append((h,probs,r,score))
    check("collective_protocol_mass",sum(sum(p) for _,p,_,_ in records),1.)
    masses = Counter()
    for h,p,r,u in records:
        masses[h[:2]] += u
    optimum = sum(16**(t-1)*w**t for w in masses.values())
    actual = sum(coeff(p,[x*u/(16*masses[h[:2]]) for x in r],t)
                 for h,p,r,u in records)
    check("simulator_elimination",actual,optimum)
    # Eq. (4), with nonconstant sign-invariant tensor weights.
    def weight(h):
        return (1+h[0]%2)*(1+3*(h[1]%2))
    S = sum(u*weight(h) for h,p,r,u in records)
    cost = 0.
    for h,p,r,u in records:
        wt = u*weight(h)/S
        w = norm([x**t*y**(1-t) for x,y in zip(p,r)])
        cost -= wt*log(weight(h))
        cost += wt*fsum(v*(log(wt*v/x)+(1-t)/t*log(v/y))
                        for v,x,y in zip(w,p,r) if v > 0)
    check("variational_identity",cost,-log(S))


def main():
    params = [.01,.1,.25,.5,.75,.85,.9,.97,.99]
    orders = [.03,.07,.2,.37,.5,.63,.75,.89,.97]
    for a,t in product(params,orders):
        for m in (0,1):
            low_depth(a,t,m)
        tree(a,t)
    sample = []
    for m,a in product((0,1),params):
        t = minimizer(m,a)
        p,q = group(m,a,t)
        c = value(m,a,t)
        if t != 1:
            check("interior_stationarity",envelope_slope(m,a,t),0.)
        for j in range(1,1000):
            s = j/1000
            check("saddle_lower_violation",max(0.,c-coeff(p,q,s)),0.)
            check("saddle_upper_violation",max(0.,coeff(p,q,s)-value(m,a,s)),0.)
        ratios = {k:checked_overlap(p,q,t,k) for k in (1,2,4,8,16,32,64,128)}
        sample.append(dict(m=m,a=a,alpha=t,C=c,
             normalized_overlap_k128=ratios[128],
             min_sqrt_k_times_normalized_overlap=min(sqrt(k)*v for k,v in ratios.items())))
    report = dict(passed=True,counts=counts,max_abs_errors=errors,
                  deterministic_seed=709181,low_depth_pairs=sample,
                  scope="Floating point checks of identities and sample protocols. No exhaustive search or proof.")
    text = json.dumps(report,sort_keys=True,indent=2,allow_nan=False)
    if "--write" in sys.argv:
        Path(__file__).with_suffix(".json").write_text(text+"\n",encoding="utf-8")
    print(text)


if __name__=="__main__":
    main()

"""Numerical diagnostics for instrument_two.md. The analytic proof covers all parameters."""
from math import sqrt, isclose
import json
from pathlib import Path


def envelope(a, b, y):
    c = sqrt(1-y*y)
    L = 1 + 3*a*y + b*c
    R = sqrt(L*L + 4*b*b*y*y)
    return (1+(a+2)*y + b*c + R)/(4*(1+y)), L/R


def labels(a, b, x, y):
    c = sqrt(1-y*y)
    f = sqrt(1-x*x)
    return ((1+x)*(1+a*y+b*c)/4,
            (1-x)*(1-a*y+b*c)/4,
            (1+a*x+b*f)*(1-y)/4,
            (1-a*x+b*f)*(1+y)/4)


def check():
    if not __debug__:
        raise RuntimeError("Do not disable asserts")
    data = {"parameters": 0, "envelope_rebuilds": 0, "direct_label_chords": 0,
            "derivative_tests": 0, "strict_regime_checks": 0}
    threshold = 1/sqrt(5)
    for a in [n/100 for n in range(1,100)]+[threshold, threshold+1e-4, threshold-1e-4]:
        b = sqrt(1-a*a)
        s = (1+b)/2
        data["parameters"] += 1
        candidates = []
        for n in range(2001):
            y = n/2000
            score, x = envelope(a,b,y)
            A = labels(a,b,x,y)[0]
            B = labels(a,b,x,-1)[2]
            assert abs((A+y*B)/(1+y)-score) < 1e-12
            if a <= threshold:
                assert score <= s + 1e-12
            if 0 < y < 1:
                derivative = (1+x)*(a-b*y/sqrt(1-y*y))/4
                J = ((1+y)*derivative+B-A)*4/(1+x)
                w = sqrt((1-x)/(1+x))
                J2 = 2*a+(1-a)*w*w+2*b*w-b*(1+y)/sqrt(1-y*y)
                assert abs(J-J2) < 1e-9
                if y >= a > threshold:
                    assert J < 0
                data["derivative_tests"] += 1
            data["envelope_rebuilds"] += 1
            candidates.append((score,y))
        _, mid = max(candidates)
        lo, hi = max(0,mid-.001), min(1,mid+.001)
        for _ in range(65):
            x1, x2 = (2*lo+hi)/3, (lo+2*hi)/3
            if envelope(a,b,x1)[0] < envelope(a,b,x2)[0]:
                lo = x1
            else:
                hi = x2
        y = (lo+hi)/2
        score, x = envelope(a,b,y)
        if a > threshold:
            assert 0 < y < a and score > s
            assert labels(a,b,x,y)[0] > y*labels(a,b,x,-1)[2]
            data["strict_regime_checks"] += 1
        else:
            assert isclose(score, s, abs_tol=1e-12)
        # Independently enumerate both endpoints of mean-zero chords.
        # A single posterior grid includes both signs and the origin.
        for j in range(31):
            x = j/30
            N = 24
            neg = [max(labels(a,b,x,-n/N)) for n in range(N+1)]
            pos = [max(labels(a,b,x,n/N)) for n in range(N+1)]
            for i in range(N+1):
                for j in range(N+1):
                    if i+j:
                        chord=(i*pos[j]+j*neg[i])/(i+j)
                        assert chord <= score + 1e-10
                        data["direct_label_chords"] += 1
    return data


if __name__ == "__main__":
    results = check()
    results["passed"] = True
    results["arithmetic"] = "floating point, diagnostics only"
    payload = json.dumps(results, indent=2)
    print(payload)
    Path(__file__).with_suffix(".json").write_text(payload+"\n",encoding="utf-8")

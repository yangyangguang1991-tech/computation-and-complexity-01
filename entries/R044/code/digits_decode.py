"""Check coverage before decoding. Keep the period-wide classification separate from the query."""
from pathlib import Path
from math import prod
import json
import sys
from period_divisors import Certificate
from decoder_decoder import query
from digits_periods import analyze


def solve(data):
    cert = Certificate(data["alphabets"],data["words"])
    if cert.reason:
        return cert.describe()
    general = analyze(cert.deadline)
    answer = dict(feasible=True,period_analysis=general, primitive_lengths=cert.sizes)
    if "settings" in data:
        result = query(cert,data["phases"],data["settings"])
        assert result["modulus"] in general["terminal_moduli"]
        answer["query"] = result
    return answer


def all_examples():
    from digits_clocks import make
    checked = []
    for n in [1,420,840,900,1260,2310,2520,4620,5400,27720,30030]:
        for m in analyze(n)["terminal_moduli"]:
            data = make(n,m)
            result = solve(data)
            answer = result["query"]
            assert answer["modulus"]==m
            words = data["words"]
            matches = [t for t in range(n) if all(w[(t+a)%len(w)]==s
                       for w,a,s in zip(words,data["phases"],data["settings"]))]
            assert len(matches)==1 and matches[0]%m==answer["residue"]
            checked.append(dict(n=n,m=m,alphabets=data["alphabets"],unique_time=matches[0],
                                recovered=answer["residue"],status=answer["status"]))
    # Individual digit clocks demonstrate successful schedules even at forbidden periods.
    digits = []
    for n in (420,840,900,2310,1260,4620,30030):
        alphabets,words,phases,settings = [],[],[],[]
        for p,e in analyze(n)["prime_powers"]:
            for j in range(e):
                alphabets.append(p)
                words.append([i//(p**j) for i in range(p**(j+1))])
                phases.append(-len(words)**2)
                settings.append(words[-1][(n-17+phases[-1])%len(words[-1])])
        assert prod(alphabets)==n
        result = solve(dict(words=words,alphabets=alphabets,phases=phases,settings=settings))
        assert result["query"]["residue"]==n-17 and result["query"]["modulus"]==n
        digits.append(result)
    return dict(witnesses=checked,digit_clocks=digits)


if __name__=="__main__":
    if len(sys.argv)>2:
        raise SystemExit("supply at most one calendar file")
    result = all_examples() if len(sys.argv)==1 else solve(json.loads(Path(sys.argv[1]).read_text(encoding="utf-8-sig")))
    print(json.dumps(result,indent=2))

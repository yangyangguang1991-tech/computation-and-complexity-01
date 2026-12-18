"""A triangular mixed-radix schedule and an independent four-site obstruction."""
from argparse import ArgumentParser
import json


def cascade():
    # After the raw 5-residue, the first site gives both low 3 and low 2.
    alphabets = [6,5,3,5]
    words = [
        [(t%3 + t%5)%3 + 3*((t%2 + t%3)%2) for t in range(30)],
        [t%5 for t in range(5)],
        [(t//3 + t%5)%3 for t in range(45)],
        [(t//5 + t%2)%5 for t in range(50)],
    ]
    offsets = [13,-4,9,35]
    settings = [w[(317+s)%len(w)] for w,s in zip(words,offsets)]
    return {"alphabets":alphabets,"words":words,"phases":offsets,"settings":settings}


def distributed():
    from decoder_obstruction import generate
    switched = generate(2,3,5)
    high = [[t//p for t in range(p*p)] for p in [2,3,5]]
    return {"alphabets":[30,2,3,5],"words":[switched["words"][0], *high],
            "phases":[0,0,0,0], "settings":[0,0,0,0]}


def delayed():
    from decoder_decoder import prepend
    from decoder_obstruction import generate
    data = prepend(generate(2,3,5),6)
    data.update(phases=[-5,8],settings=[37,7])
    return data


if __name__ == "__main__":
    variants = {"cascade":cascade,"distributed":distributed,"delayed":delayed}
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("example",choices=variants,nargs="?",default="cascade")
    args = parser.parse_args()
    print(json.dumps(variants[args.example](),sort_keys=True,indent=2))

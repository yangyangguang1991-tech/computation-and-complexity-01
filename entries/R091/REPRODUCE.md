# Reproducing CC-01-R091 · Semi-honest feasibility without shared setup under a fixed worst-case message bound

[Entry](README.md) · [Evidence](EVIDENCE.md)

## Integrity and mathematical checks

Run the following commands from this directory with Python 3.11 or later and assertions enabled. The first checks files and links. The second runs the designated tests on isolated copies.

~~~sh
python -B verify.py
python -B compute.py
~~~

Use Python 3.11 or later to run `python -B verify.py` from this directory. The integrity check validates the local manifest and parses Python and JSON files.

[Program and data index](code/INDEX.md)

Install Node.js for the JavaScript checks. Run `python -B compute.py` to execute these checks on temporary copies.

~~~text
python -B tools/replay.py
~~~

## Interpretation

For independent Bernoulli outputs with probabilities x and y of one, the common mass with the ideal fair diagonal law is min(xy,1/2)+min((1-x)(1-y),1/2). Cauchy-Schwarz gives √(xy)+√((1-x)(1-y)) at most one. The maximum capped sum occurs at x=y=1/√(2), giving error √(2)-1. Forced agreement with independent coins forces a constant output. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/replay.py](tools/replay.py)

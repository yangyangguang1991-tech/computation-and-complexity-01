# Reproducing CC-01-R097 · Redundant distance congruences and a nonlinear obstruction

[Entry](README.md) · [Evidence](EVIDENCE.md)

## Integrity and mathematical checks

Run the following commands from this directory with Python 3.11 or later and assertions enabled. The first checks files and links. The second runs the designated tests on isolated copies.

~~~sh
python -B verify.py
python -B compute.py
~~~

[Independent calculation](tools/independent.py) — Counts all pair distances in each of the three length-eight witnesses and checks the integral barycenter.

For the exhaustive length-eight check, translate a word to zero by XOR. This preserves parity and all distances. Candidate nonzero words have even weight at least four. Intersecting the allowed neighbor sets and adding words in increasing order visits every normalized code once. The three profiles (70,4,4), (72,0,6) and (73,0,5) occur 2,730, 2,730 and 10,920 times, respectively. No normalized code has the profile (72,1,5). This check concerns the specified identities or finite cases. The extent of the general claim is given in the manuscript.

Use Python 3.11 or later to run `python -B verify.py` from this directory. The integrity check validates the local manifest and parses Python and JSON files.

[Program and data index](code/INDEX.md)

Run `python -B compute.py` to execute these checks on temporary copies.

~~~text
python -B tools/independent.py
~~~

## Interpretation

Sum the distance counts in each row and compute the weighted average coordinatewise. Then test whether the integral average is realized by any admissible code. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/independent.py](tools/independent.py)

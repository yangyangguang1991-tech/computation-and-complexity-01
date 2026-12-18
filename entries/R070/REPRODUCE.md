# Reproducing CC-01-R070 · Seven and eight inputs and the price of symmetry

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

The direct and order-three computations test distinct enumeration routes. The transposition script uses the supplied rank records. The length-41 witness and the 69-term higher-order construction are separate assertions. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/replay.py](tools/replay.py)

## Catalogue dependencies

From the entry root run the following Python commands with assertions enabled. Use NumPy for the accelerated support search. These supplementary commands can take considerably longer than checking stored witnesses.

1. `python code/verify_restricted_rank.py` enumerates minimum seven-mode supports of size 24.
2. `python code/verify_catalog_rank.py` extends the classification to size 25 and excludes size 38 in eight modes.
3. `python code/verify_catalog_audit.py` checks the supplied tables independently. The remaining symmetry exclusions use `python code/verify_catalog_weak40.py`. They do not establish a larger unrestricted lower bound.
4. For the upper constructions run `python code/verify_catalog_upper.py` and `python code/verify_catalog_more.py`.

The phase in the positive-exponent convention is the negative modulo three of the phase used with a negative exponent.

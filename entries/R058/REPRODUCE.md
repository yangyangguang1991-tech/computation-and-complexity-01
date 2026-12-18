# Reproducing CC-01-R058 · A proposed sub-bit approximation for E27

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

The supplied grid verifier and independent arithmetic test cover specific reductions of the approximation problem. The E27 source record also discusses a formalized bound and a separate numerical estimate. This approximation leaves the zero-gap question open. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Independent interval and affine checks

The interval check verifies 7,152 coefficients and tests 1,679,616 central nodes and 106,896 intermediate nodes. The affine check counts 1,344 permutations and includes a negative control omitting the transpose. Both checks run under the default command. The analytic reduction to conjugate pairs is a separate lemma in the paper.

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/replay.py](tools/replay.py)
- [code/verify_restricted_independent.py](code/verify_restricted_independent.py)
- [code/verify_restricted_affine.py](code/verify_restricted_affine.py)

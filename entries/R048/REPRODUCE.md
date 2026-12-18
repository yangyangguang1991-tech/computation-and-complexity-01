# Reproducing CC-01-R048 · Full-weight budgets and a missing-pattern exponent

[Entry](README.md) · [Evidence](EVIDENCE.md)

## Integrity and mathematical checks

Run the following commands from this directory with Python 3.11 or later and assertions enabled. The first checks files and links. The second runs the designated tests on isolated copies.

~~~sh
python -B verify.py
python -B compute.py
~~~

[Independent calculation](tools/independent.py) — Counts covered tables at small request sizes and bounds the discrepancy from the Poisson expression. This check concerns the specified identities or finite cases. The extent of the general claim is given in the manuscript.

Use Python 3.11 or later to run `python -B verify.py` from this directory. The integrity check validates the local manifest and parses Python and JSON files.

[Program and data index](code/INDEX.md)

Run `python -B compute.py` to execute these checks on temporary copies.

~~~text
python -B tools/independent.py
~~~

## Interpretation

Keep the order of the three limits explicit. Compare the exponent of the ternary construction and that of independent rows at the same row multiplier. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Recurrence and analytic comparisons

Install NumPy before running the tests. The integer implementation in [the recurrence verifier](tools/recurrence.py) reconstructs the bounds through 519 rows. Its final comparisons use rational intervals. The tightest indices are 405 and 159. The two-block bound deducts the entire estimated negative tail. The printed decimal margins summarize exact rational comparisons.

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/independent.py](tools/independent.py)
- [tools/recurrence.py](tools/recurrence.py)

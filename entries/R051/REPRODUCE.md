# Reproducing CC-01-R051 · Critical rank and the cost of reading a linear table

[Entry](README.md) · [Evidence](EVIDENCE.md)

## Integrity and mathematical checks

Run the following commands from this directory with Python 3.11 or later and assertions enabled. The first checks files and links. The second runs the designated tests on isolated copies.

~~~sh
python -B verify.py
python -B compute.py
~~~

[Independent calculation](tools/independent.py) — Checks exact stopping-time tails for binary matrices by enumerating the span process and verifies the geometric excess constant. This check concerns the specified identities or finite cases. The extent of the general claim is given in the manuscript.

Use Python 3.11 or later to run `python -B verify.py` from this directory. The integrity check validates the local manifest and parses Python and JSON files.

[Program and data index](code/INDEX.md)

Install Node.js for the JavaScript checks. Run `python -B compute.py` to execute these checks on temporary copies.

~~~text
python -B tools/independent.py
python -B tools/replay.py
~~~

## Interpretation

Gross et al., Theorem VII.3 on PDF page 20, is the direct fixed-rate benchmark with coefficient q/(q-1)<sup>2</sup>. Results on bias of random linear codes address a different objective. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/independent.py](tools/independent.py)
- [tools/replay.py](tools/replay.py)

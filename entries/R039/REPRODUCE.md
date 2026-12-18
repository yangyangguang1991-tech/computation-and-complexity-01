# Reproducing CC-01-R039 · Site-dependent kernels, coloring and odd cycles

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

## Exact checks for the one-step optimum

The replay requires Python 3.11 or later and Node.js 18 or later. The matrix-power calculation regenerates the subdivision certificate. The Fourier verifier independently reconstructs the signs from its paths and indices. The matrix-power output must equal the stored input to this second check. The graph verifier also checks the odd-cycle witnesses. From a temporary copy of the code directory, each check can be run separately.

~~~sh
python -B verify_horizon_optimum.py
node verify_horizon_fourier.cjs
python -B horizon_bipartite.py
~~~

The first two computations cover 140 rectangles and four boxes. The second checks 12,712 coefficients and 1,368 relatively open faces. The graph check covers 1,100 labeled graphs, including 672 odd-cycle witnesses.

## Interpretation

Cube the second transition matrix and sum a row to check the normalization. Examine whether the preferred roles at the two ends of every edge can be assigned around an odd cycle. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/replay.py](tools/replay.py)

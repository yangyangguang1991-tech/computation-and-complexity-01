# Reproducing CC-01-R005 · CNOT costs of score-optimal shadow circuits

[Entry](README.md) · [Evidence](EVIDENCE.md)

## Integrity and mathematical checks

Run the following commands from this directory with Python 3.11 or later and assertions enabled. The first checks files and links. The second runs the designated tests on isolated copies.

~~~sh
python -B verify.py
python -B compute.py
~~~

[Independent calculation](tools/independent.py) — Propagates every full-support Pauli input through the three- and four-qubit circuit witnesses. This check concerns the specified identities or finite cases. The extent of the general claim is given in the manuscript.

Use Python 3.11 or later to run `python -B verify.py` from this directory. The integrity check validates the local manifest and parses Python and JSON files.

[Program and data index](code/INDEX.md)

Run `python -B compute.py` to execute these checks on temporary copies.

~~~text
python -B tools/independent.py
~~~

## Interpretation

The gate witnesses and orbit counts answer different questions. Run the breadth-first search separately for each topology in a temporary copy. Orbit sizes need not equal the number of states at a given depth. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Four-qubit exhaustive search

From the entry root, run an independent exhaustive search in Node.js with no third-party packages.

~~~sh
node code/four-site.cjs
~~~

The [program](code/four-site.cjs) builds the symplectic planes and explores the reachable states using the specified physical edges. It prints JSON. Each layer gives the state count, maximum score and count at score 449. Both searches visit 1,523,200 states. The optimal orbits have 648 and 3,888 states, with minimum path costs eight and seven in that order. The last path layer has 648 states at distance nine. It contains no maximizing state. This optional search concerns Clifford circuits without ancillas.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/independent.py](tools/independent.py)

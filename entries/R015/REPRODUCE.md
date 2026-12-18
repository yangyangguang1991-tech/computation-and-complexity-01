# Reproducing CC-01-R015 · Weighted Pauli bounds on subdivisions of K4

[Entry](README.md) · [Evidence](EVIDENCE.md)

## Integrity and mathematical checks

Run the following commands from this directory with Python 3.11 or later and assertions enabled. The first checks files and links. The second runs the designated tests on isolated copies.

~~~sh
python -B verify.py
python -B compute.py
~~~

[Independent calculation](tools/independent.py) — Checks every admissible branch subset and every edge-length vector in the range 1 through 5 on the subdivided complete graph. This check concerns the specified identities or finite cases. The extent of the general claim is given in the manuscript.

Use Python 3.11 or later to run `python -B verify.py` from this directory. The integrity check validates the local manifest and parses Python and JSON files.

[Program and data index](code/INDEX.md)

Run `python -B compute.py` to execute these checks on temporary copies.

~~~text
python -B tools/independent.py
~~~

## Interpretation

Barahona and Mahjoub, Theorem 4.4 (p. 378) and Sections 5 and 6, classify the facets for subdivisions of K4. The use of a branch subset to index the resulting inequalities and the quantum bounds require separate arguments. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/independent.py](tools/independent.py)

## Optional linear programs

Use a writable copy of the entry root. Install glpk.js 5.0.0 separately and set GLPK_MODULE to the absolute path of its dist/glpk.js file. Set RESEARCH_RUN_DIR to a fresh writable directory for numerical output. These supplementary floating-point searches do not certify a global optimum and are separate from the registered exact tests.

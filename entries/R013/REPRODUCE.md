# Reproducing CC-01-R013 · The quantum graph speed and three colors

[Entry](README.md) · [Evidence](EVIDENCE.md)

## Integrity and mathematical checks

Run the following commands from this directory with Python 3.11 or later and assertions enabled. The first checks files and links. The second runs the designated tests on isolated copies.

~~~sh
python -B verify.py
python -B compute.py
~~~

[Independent calculation](tools/independent.py) — Checks the Pauli realization of every properly three-colored graph on up to four vertices. This check concerns the specified identities or finite cases. The extent of the general claim is given in the manuscript.

Use Python 3.11 or later to run `python -B verify.py` from this directory. The integrity check validates the local manifest and parses Python and JSON files.

[Program and data index](code/INDEX.md)

Run `python -B compute.py` to execute these checks on temporary copies.

~~~text
python -B tools/independent.py
~~~

## Interpretation

Check the eight-vertex witness against its weights and each of the three partitions containing a clique. The remaining class of three-colorable graphs requires a separate argument. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/independent.py](tools/independent.py)

## Optional linear programs

Use a writable copy of the entry root. Install glpk.js 5.0.0 separately and set GLPK_MODULE to the absolute path of its dist/glpk.js file. Set RESEARCH_RUN_DIR to a fresh writable directory for numerical output. These supplementary floating-point searches do not certify a global optimum and are separate from the registered exact tests.

Run the following commands with Node.js from the entry root. The last argument of the direction search is the optional coordinate cap. The two runs attempt 160 directions each, retaining 154 and 160 distinct directions, respectively. The alternating runs use 120 and 60 initial states and at most eight iterations. These settings are independent of the 23,064 graph embedding tests.

~~~sh
node code/three_bases_search14.cjs 5 120 8
node code/three_bases_search14.cjs 6 60 8
node code/three_bases_facets14.cjs 5 160 12 0
node code/three_bases_facets14.cjs 5 160 12 0.125
~~~

The complete numerical records, including the random seeds, are in the final JSON block of [the code index](code/INDEX.md). Elapsed time is excluded. Omitted and null caps both denote the unrestricted run. Numerical rounding can vary across solver builds.

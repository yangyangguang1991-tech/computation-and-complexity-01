# Reproducing CC-01-R081 · Equality testing for two heterogeneous budget lists

[Entry](README.md) · [Evidence](EVIDENCE.md)

## Integrity and mathematical checks

Run the following commands from this directory with Python 3.11 or later and assertions enabled. The first checks files and links. The second runs the designated tests on isolated copies.

~~~sh
python -B verify.py
python -B compute.py
~~~

[Independent calculation](tools/independent.py) — Checks the layer decomposition of the heterogeneous cross capacity and the strict loss for crossed coordinates. This check concerns the specified identities or finite cases. The extent of the general claim is given in the manuscript.

Use Python 3.11 or later to run `python -B verify.py` from this directory. The integrity check validates the local manifest and parses Python and JSON files.

[Program and data index](code/INDEX.md)

Run `python -B compute.py` to execute these checks on temporary copies.

~~~text
python -B tools/independent.py
~~~

## Interpretation

Classify each pair of senders using the sign of the product of the two coordinate differences. Check the naive cuts and the crossed constraints on the same instance. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Supporting paper calculations

The quantum comparison examples use integer and rational calculations in the Python standard library. Run the following additional command in the entry directory. The [checker](check_companion.py) copies the inputs to a temporary directory and compares the regenerated data with the stored JSON.

~~~sh
python -B check_companion.py
~~~

- [catalog_quantum.json](code/catalog_quantum.json)
- [verify_catalog_quantum.py](code/verify_catalog_quantum.py)

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/independent.py](tools/independent.py)

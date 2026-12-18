# Reproducing CC-01-R025 · Uniform families with a prescribed number of disjoint pairs

[Entry](README.md) · [Evidence](EVIDENCE.md)

## Integrity and mathematical checks

Run the following commands from this directory with Python 3.11 or later and assertions enabled. The first checks files and links. The second runs the designated tests on isolated copies.

~~~sh
python -B verify.py
python -B compute.py
~~~

[Independent calculation](tools/independent.py) — Exhausts all admissible two-uniform families on four to six elements and compares the optimum for every exact pair budget. This check concerns the specified identities or finite cases. The extent of the general claim is given in the manuscript.

Use Python 3.11 or later to run `python -B verify.py` from this directory. The integrity check validates the local manifest and parses Python and JSON files.

[Program and data index](code/INDEX.md)

Run `python -B compute.py` to execute these checks on temporary copies.

~~~text
python -B tools/independent.py
~~~

## Interpretation

Count the disjoint pairs directly in the extremal family. In the upper bound distinguish the dimension of the nonsingular paired subspace from the maximum dimension of an isotropic subspace. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Additional tests in the computation command

The exact disjointness graph module is included.

- [verify_almost_intersecting_exact.py](code/verify_almost_intersecting_exact.py)

## Disjoint pairs

The projection function maximizes over all pair counts up to the specified budget. The exact-count formula applies at one fixed count. The prefix maximum over feasible counts checks the difference between these interfaces.

The budget comparison uses 121,406 parameter triples and is part of [compute.py](compute.py) and its [prefix comparison](tools/budget.py). It includes the value 21 at (8, 3, 2).

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/independent.py](tools/independent.py)
- [tools/additional.py](tools/additional.py) runs [code/verify_almost_intersecting_exact.py](code/verify_almost_intersecting_exact.py)
- [tools/budget.py](tools/budget.py)

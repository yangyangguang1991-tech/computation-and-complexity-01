# Reproducing CC-01-R023 · Two-axis capacity and concentration of Bell pairs

[Entry](README.md) · [Evidence](EVIDENCE.md)

## Integrity and mathematical checks

Run the following commands from this directory with Python 3.11 or later and assertions enabled. The first checks files and links. The second runs the designated tests on isolated copies.

~~~sh
python -B verify.py
python -B compute.py
~~~

[Independent calculation](tools/independent.py) — Enumerates all two-site measurement schedules with up to four rows, both with and without the joint readout. This check concerns the specified identities or finite cases. The extent of the general claim is given in the manuscript.

Use Python 3.11 or later to run `python -B verify.py` from this directory. The integrity check validates the local manifest and parses Python and JSON files.

[Program and data index](code/INDEX.md)

Run `python -B compute.py` to execute these checks on temporary copies.

~~~text
python -B tools/independent.py
~~~

## Interpretation

Compare the capacity at zero matching budget with the product measurement value. At each jump, verify the existence of a matching of the required size in the hardware graph. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Disjoint pairs

The projection function maximizes over all pair counts up to the specified budget. The exact-count formula applies at one fixed count. The prefix maximum over feasible counts checks the difference between these interfaces.

The budget comparison uses 121,406 parameter triples and is part of [compute.py](compute.py) and its [prefix comparison](tools/budget.py). It includes the value 21 at (8, 3, 2). It also runs the symmetric Pauli readout verifier.

The [exact almost-intersecting enumeration](code/almost_intersecting_exact.py) supplies the finite set-system check alongside the projection calculation.

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/independent.py](tools/independent.py)
- [tools/budget.py](tools/budget.py)

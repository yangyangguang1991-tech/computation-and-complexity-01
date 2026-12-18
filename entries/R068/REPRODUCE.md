# Reproducing CC-01-R068 · Growth of a restricted multiplication recursion

[Entry](README.md) · [Evidence](EVIDENCE.md)

## Integrity and mathematical checks

Run the following commands from this directory with Python 3.11 or later and assertions enabled. The first checks files and links. The second runs the designated tests on isolated copies.

~~~sh
python -B verify.py
python -B compute.py
~~~

[Independent calculation](tools/independent.py) — Isolates the positive recurrence root with a rational interval of width below 10<sup>-20</sup>. This check concerns the specified identities or finite cases. The extent of the general claim is given in the manuscript.

Use Python 3.11 or later to run `python -B verify.py` from this directory. The integrity check validates the local manifest and parses Python and JSON files.

[Program and data index](code/INDEX.md)

Run `python -B compute.py` to execute these checks on temporary copies.

~~~text
python -B tools/independent.py
~~~

## Interpretation

Keep the output coordinate distinguished when enumerating orbits. Substitute the three resulting expansion sizes back into the restricted recursion. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/independent.py](tools/independent.py)

## Scope of the finite checks

Run each command from the entry directory with Python 3.11 or later and assertions enabled.

- The registered command `python tools/independent.py` isolates the positive root of the degree-six equation.
- Run `python code/verify_product_rank.py` for the seven-input trace certificate, including its support orbits.
- Run `python code/verify_restricted_rank.py --verbose` for the orbit enumeration, the capacity filter and the six marked-output cases. The capacity and uniqueness checks are internal stages of this same run. NumPy accelerates the search. The standard-library path can be selected with `--scalar`. The unique orbit statement uses the specified local equivalence relation.

Only the first command belongs to the default check.

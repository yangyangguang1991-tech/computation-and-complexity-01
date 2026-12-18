# Reproducing CC-01-R031 · Balanced stabilizer-basis coverings

[Entry](README.md) · [Evidence](EVIDENCE.md)

## Integrity and mathematical checks

Run the following commands from this directory with Python 3.11 or later and assertions enabled. The first checks files and links. The second runs the designated tests on isolated copies.

~~~sh
python -B verify.py
python -B compute.py
~~~

[Independent calculation](tools/independent.py) — Enumerates binary isotropic spaces through three qubits and counts all maximal extensions of every hyperplane.

The incidence test also reconstructs all 135 three-qubit bases and all 315 isotropic lines. It branches over every assignment of nonnegative integer multiplicities with the specified line sum. A forced line value fixes its last remaining variable, and a zero residual forces all remaining variables to vanish. The completed assignments give no solution at multiplicity one and 378 labeled solutions at multiplicity two. This check concerns the specified identities or finite cases. The extent of the general claim is given in the manuscript.

Use Python 3.11 or later to run `python -B verify.py` from this directory. The integrity check validates the local manifest and parses Python and JSON files.

[Program and data index](code/INDEX.md)

Run `python -B compute.py` to execute these checks on temporary copies.

~~~text
python -B tools/independent.py
~~~

## Interpretation

Count incidences in both directions and check divisibility of the resulting total. For the four-qubit construction, verify the coverage of each subspace individually. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/independent.py](tools/independent.py)

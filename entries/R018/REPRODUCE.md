# Reproducing CC-01-R018 · Finite powers recovering the weighted independence number

[Entry](README.md) · [Evidence](EVIDENCE.md)

## Integrity and mathematical checks

Run the following commands from this directory with Python 3.11 or later and assertions enabled. The first checks files and links. The second runs the designated tests on isolated copies.

~~~sh
python -B verify.py
python -B compute.py
~~~

[Independent calculation](tools/independent.py) — Constructs a four-outcome independent-set distribution for every feasible half-integral vector on at most four vertices. This check concerns the specified identities or finite cases. The extent of the general claim is given in the manuscript.

Use Python 3.11 or later to run `python -B verify.py` from this directory. The integrity check validates the local manifest and parses Python and JSON files.

[Program and data index](code/INDEX.md)

Run `python -B compute.py` to execute these checks on temporary copies.

~~~text
python -B tools/independent.py
~~~

## Additional exact checks

In a temporary copy of the code directory, use Node.js to run the following commands.

~~~sh
node verify_finite_pauli_power.cjs
node power_rounding.cjs selftest
node power_rounding.cjs check power_rounding_example.json
~~~

The first command checks the formulas on a finite grid and the matrix witness. The next two exercise the rounding test and verify an explicit rational input. The theorem for arbitrary real powers uses the inequalities in the paper.

## Interpretation

Check the scaling from the exponent on a Pauli expectation to the exponent on its square. On the complement of the seven-cycle, compare the exact witness with the bound obtained from edge inequalities alone. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/independent.py](tools/independent.py)

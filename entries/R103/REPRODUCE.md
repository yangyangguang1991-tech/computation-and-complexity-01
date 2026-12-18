# Reproducing CC-01-R103 · The sharp fourth moment of a two-local Pauli sum

[Entry](README.md) · [Evidence](EVIDENCE.md)

## Integrity and mathematical checks

Run the following commands from this directory with Python 3.11 or later and assertions enabled. The first checks files and links. The second runs the designated tests on isolated copies.

~~~sh
python -B verify.py
python -B compute.py
~~~

The [independent finite calculation](tools/local_proof.py) enumerates all 728 nonzero diagonal coefficient choices from the signed ternary cube for three qubits. It tests only the stated finite cases.

Use Python 3.11 or later to run `python -B verify.py` from this directory. The integrity check validates the local manifest and parses Python and JSON files.

[Program and data index](code/INDEX.md)

Run `python -B compute.py` to execute these checks on temporary copies.

~~~text
python -B tools/local_proof.py
~~~

## Interpretation

Enumerate the eight computational basis states and their eigenvalues. Normalize both moments by eight before dividing the fourth moment by the square of the second. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/local_proof.py](tools/local_proof.py)

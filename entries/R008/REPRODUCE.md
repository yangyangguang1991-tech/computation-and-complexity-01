# Reproducing CC-01-R008 · Spreading two Pauli generators on a tree

[Entry](README.md) · [Evidence](EVIDENCE.md)

## Integrity and mathematical checks

Run the following commands from this directory with Python 3.11 or later and assertions enabled. The first checks files and links. The second runs the designated tests on isolated copies.

~~~sh
python -B verify.py
python -B compute.py
~~~

The [independent finite calculation](tools/local_proof.py) checks the full CNOT rank and the two cut ranks for every orientation and bipartition through seven qubits. It tests only the stated finite cases.

Use Python 3.11 or later to run `python -B verify.py` from this directory. The integrity check validates the local manifest and parses Python and JSON files.

[Program and data index](code/INDEX.md)

Run `python -B compute.py` to execute these checks on temporary copies.

~~~text
python -B tools/finite.py
python -B tools/local_proof.py
~~~

## Interpretation

The finite calculation checks the two three-site extensions with local phase and Hadamard gates free. For the lower bound take the directed cross-block from the root component to its complement. A crossing CNOT changes at most one output row of this block. The global rank of S−I for an isolated CNOT is two. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/finite.py](tools/finite.py)
- [tools/local_proof.py](tools/local_proof.py)

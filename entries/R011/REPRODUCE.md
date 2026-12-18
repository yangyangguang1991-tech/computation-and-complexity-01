# Reproducing CC-01-R011 · An exact four-T compiler and a five-T obstruction

[Entry](README.md) · [Evidence](EVIDENCE.md)

## Integrity and mathematical checks

Run the following commands from this directory with Python 3.11 or later and assertions enabled. The first checks files and links. The second runs the designated tests on isolated copies.

~~~sh
python -B verify.py
python -B compute.py
~~~

The [independent finite calculation](tools/local_proof.py) checks the 176 signed representatives by Pauli-basis propagation. It compares 129,536 transition probabilities over the exact quadratic field, without a numerical optimizer. It tests only the stated finite cases.

Use Python 3.11 or later to run `python -B verify.py` from this directory. The integrity check validates the local manifest and parses Python and JSON files.

[Program and data index](code/INDEX.md)

Install Node.js for the JavaScript checks. Run `python -B compute.py` to execute these checks on temporary copies.

~~~text
python -B tools/local_proof.py
python -B tools/replay.py
~~~

The three checks use the same local 176-case certificate. To compile the supplied example directly, open a disposable copy of the code directory and run

~~~text
node compile_four_t.cjs four_t_100_qubit_input.json result.json
node verify_four_t_compiler.cjs
~~~

## Interpretation

The local certificate contains 176 representatives. The compiler test covers 4,284 circuits. The 100-qubit input and reference mixture accompany the compiler. The programs share the pinned local certificate, so agreement alone cannot establish its completeness. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/local_proof.py](tools/local_proof.py)
- [tools/replay.py](tools/replay.py)

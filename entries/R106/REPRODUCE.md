# Reproducing CC-01-R106 · Finite witnesses for maximal three-error correction

[Entry](README.md) · [Evidence](EVIDENCE.md)

## Integrity and mathematical checks

Run the following commands from this directory with Python 3.11 or later and assertions enabled. The first checks files and links. The second runs the designated tests on isolated copies.

~~~sh
python -B verify.py
python -B compute.py
~~~

[Independent calculation](tools/independent.py) — Checks both syndrome counts and the input sizes of the radius-three enumeration. This check concerns the specified identities or finite cases. The extent of the general claim is given in the manuscript.

Use Python 3.11 or later to run `python -B verify.py` from this directory. The integrity check validates the local manifest and parses Python and JSON files.

[Program and data index](code/INDEX.md)

Run `python -B compute.py` to execute these checks on temporary copies.

~~~text
python -B tools/independent.py
~~~

## Interpretation

The witness_three.json columns are pairs (X syndrome, Z syndrome) in low-bit-first check order. The Y syndrome is their XOR. To reconstruct a check row use the Z syndrome column for its X half and the X syndrome column for its Z half. The 28-qubit zero-syndrome logical witness is X0 Z1 X2 X11 Z13 X25 Y27. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Additional tests in the computation command

The integer bit-set checker prints the covered and omitted counts at every radius through six. The moments check reads six rows of summary statistics. It verifies their aggregation, without rerunning the 4,800 simulated paths.

- [witness_moments.py](code/witness_moments.py)
- [coverage_counts.py](code/coverage_counts.py)

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/independent.py](tools/independent.py)
- [tools/additional.py](tools/additional.py) runs [code/witness_moments.py](code/witness_moments.py), [code/coverage_counts.py](code/coverage_counts.py)

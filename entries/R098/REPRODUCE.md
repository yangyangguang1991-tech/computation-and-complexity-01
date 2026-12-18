# Reproducing CC-01-R098 · Unique completion at binary Hamming lengths

[Entry](README.md) · [Evidence](EVIDENCE.md)

## Integrity and mathematical checks

Run the following commands from this directory with Python 3.11 or later and assertions enabled. The first checks files and links. The second runs the designated tests on isolated copies.

~~~sh
python -B verify.py
python -B compute.py
~~~

[Independent calculation](tools/independent.py) — Punctures each length-eight witness and enumerates possible additions at distance at least three. It also tests every two-word deletion from the perfect code.

Appending a parity bit sends binary codes of length seven and distance at least three to even codes of length eight and distance at least four. Puncturing that fixed bit gives the inverse. Translating a chosen codeword to zero preserves extension counts. Exhaustive enumeration gives 3,150 normalized codes of size 14, 450 of size 15 and 30 of size 16. Every one has exactly one size-16 completion. The test treats this length only. This check concerns the specified identities or finite cases. The extent of the general claim is given in the manuscript.

Use Python 3.11 or later to run `python -B verify.py` from this directory. The integrity check validates the local manifest and parses Python and JSON files.

[Program and data index](code/INDEX.md)

Run `python -B compute.py` to execute these checks on temporary copies.

~~~text
python -B tools/independent.py
~~~

## Interpretation

Track the words removed, inserted and recovered. After puncturing, enumerate the admissible additions separately for each example. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/independent.py](tools/independent.py)

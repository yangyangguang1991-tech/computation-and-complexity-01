# Reproducing CC-01-R112 · Small maximal distance-six through distance-eight codes

[Entry](README.md) · [Evidence](EVIDENCE.md)

## Integrity and mathematical checks

Run the following commands from this directory with Python 3.11 or later with NumPy and assertions enabled. The first checks files and links. The second runs the designated tests on isolated copies.

~~~sh
python -B verify.py
python -B compute.py
~~~

Use Python 3.11 or later to run `python -B verify.py` from this directory. The integrity check validates the local manifest and parses Python and JSON files.

[Program and data index](code/INDEX.md)

Run `python -B compute.py` to execute these checks on temporary copies.

~~~text
python -B tools/finite.py
~~~

The registered test runs the full generator in a temporary directory and checks its JSON. It then uses polynomial arithmetic over the field of eight elements to enumerate the transverse and paired sums. The expected three missing labels are 14173, 23535 and 32507. The larger direction tests are separate. Run the following commands on a copy of the entry to regenerate their outputs.

~~~sh
python -B code/columns_field.py
python -B code/columns_minors.py
~~~

## Interpretation

The 245-column example has 963 targets without a transversal. Within-class pairs recover 960 of these. Only three of the 32,768 principal targets with zero auxiliary tags remain uncovered at weight at most five. The six-column check covers 73,451,720 triples. The seven-column count of 116,704,364 includes mixed cases handled by projection. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/finite.py](tools/finite.py) replays [code/columns_small.py](code/columns_small.py) and checks both representation classes

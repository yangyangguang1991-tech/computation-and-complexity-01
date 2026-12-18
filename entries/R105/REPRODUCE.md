# Reproducing CC-01-R105 · A gain from extensions outside the stabilizer class

[Entry](README.md) · [Evidence](EVIDENCE.md)

## Integrity and mathematical checks

Run the following commands from this directory with Python 3.11 or later and assertions enabled. The first checks files and links. The second runs the designated tests on isolated copies.

~~~sh
python -B verify.py
python -B compute.py
~~~

Use Python 3.11 or later to run `python -B verify.py` from this directory. The integrity check validates the local manifest and parses Python and JSON files.

[Program and data index](code/INDEX.md)

Install Node.js for the JavaScript checks. Run `python -B compute.py` to execute these checks on temporary copies.

~~~text
python -B tools/replay.py
~~~

## Interpretation

Use witness_systematic.json for the 172- and 236-site examples. The witness_audit.py check covers the recorded syndrome sets. The complex extension upper bounds need separate arguments. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Additional tests in the computation command

The moments check reads six rows of summary statistics. It verifies their aggregation, without rerunning the 4,800 simulated paths.

- [witness_moments.py](code/witness_moments.py)

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/replay.py](tools/replay.py)
- [tools/additional.py](tools/additional.py) runs [code/witness_moments.py](code/witness_moments.py)

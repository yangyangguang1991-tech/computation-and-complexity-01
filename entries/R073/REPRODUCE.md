# Reproducing CC-01-R073 · Five exceptional amplitudes and a relaxation gap

[Entry](README.md) · [Evidence](EVIDENCE.md)

## Integrity and mathematical checks

Run the following commands from this directory with Python 3.11 or later and assertions enabled. The first checks files and links. The second runs the designated tests on isolated copies.

~~~sh
python -B verify.py
python -B compute.py
~~~

[Independent calculation](tools/independent.py) — Checks sorted pairing for the scalar overlap objective, including unequal register dimensions and zero padding. This check concerns the specified identities or finite cases. The extent of the general claim is given in the manuscript.

Use Python 3.11 or later to run `python -B verify.py` from this directory. The integrity check validates the local manifest and parses Python and JSON files.

[Program and data index](code/INDEX.md)

Run `python -B compute.py` to execute these checks on temporary copies.

~~~text
python -B tools/independent.py
~~~

## Interpretation

Count equal amplitudes after padding. Test whether a candidate point of the marginal relaxation can come from a single Pauli frame. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Additional tests in the computation command

The two arbitrary-sign filenames contain the same compressed integer data. The independent nonnegative certificate has 231 columns. Replay uses the standard library. Optional searches require NumPy and a SciPy build exposing the HiGHS interface. Run screening before the optional extra-row search in a scratch directory.

- [verify_public_e27.py](code/verify_public_e27.py)
- [verify_catalog_five.py](code/verify_catalog_five.py)

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/independent.py](tools/independent.py)
- [tools/additional.py](tools/additional.py) runs [code/verify_public_e27.py](code/verify_public_e27.py), [code/verify_catalog_five.py](code/verify_catalog_five.py)

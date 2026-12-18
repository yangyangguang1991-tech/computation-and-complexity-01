# Reproducing CC-01-R115 · Variance growth for product and separable inputs

[Entry](README.md) · [Evidence](EVIDENCE.md)

## Integrity and mathematical checks

Run the following commands from this directory with Python 3.11 or later and assertions enabled. The first checks files and links. The second runs the designated tests on isolated copies.

~~~sh
python -B verify.py
python -B compute.py
~~~

[Independent calculation](tools/independent.py) — Checks the one-site algebraic base by exact arithmetic in the quadratic field and brackets it with rational endpoints. This check concerns the specified identities or finite cases. The extent of the general claim is given in the manuscript.

Use Python 3.11 or later to run `python -B verify.py` from this directory. The integrity check validates the local manifest and parses Python and JSON files.

[Program and data index](code/INDEX.md)

Run `python -B compute.py` to execute these checks on temporary copies.

~~~text
python -B tools/independent.py
~~~

## Interpretation

Compare the exponential base and the polynomial factors under the same unbiasedness requirement. Specialize the uniform pair bound to zero pairs. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Supporting paper calculations

The exact route uses the standard library. The independent calculation from six local projections requires NumPy. The four input tables cover three through six sites. Run the following additional command in the entry directory. The [checker](check_companion.py) copies the inputs to a temporary directory and compares the regenerated data with the stored JSON.

~~~sh
python -B check_companion.py
~~~

- [pairing_direct.json](code/pairing_direct.json)
- [pairing_direct.py](code/pairing_direct.py)
- [pairing_exact.json](code/pairing_exact.json)
- [pairing_exact.py](code/pairing_exact.py)
- [pairing_w3.json](code/pairing_w3.json)
- [pairing_w4.json](code/pairing_w4.json)
- [pairing_w5.json](code/pairing_w5.json)
- [pairing_w6.json](code/pairing_w6.json)

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/independent.py](tools/independent.py)

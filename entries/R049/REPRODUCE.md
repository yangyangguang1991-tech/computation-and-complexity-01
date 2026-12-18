# Reproducing CC-01-R049 · A 17-bit counterexample for the binary erasure channel

[Entry](README.md) · [Evidence](EVIDENCE.md)

## Integrity and mathematical checks

Run the following commands from this directory with Python 3.11 or later and assertions enabled. The first checks files and links. The second runs the designated tests on isolated copies.

~~~sh
python -B verify.py
python -B compute.py
~~~

The [independent finite calculation](tools/local_proof.py) evaluates the six printed length-17 words by retained-set enumeration and by inclusion–exclusion over message subsets. It tests only the stated finite cases.

Use Python 3.11 or later to run `python -B verify.py` from this directory. The integrity check validates the local manifest and parses Python and JSON files.

[Program and data index](code/INDEX.md)

Install Node.js for the JavaScript checks. Run `python -B compute.py` to execute these checks on temporary copies.

~~~text
python -B tools/finite.py
python -B tools/local_proof.py
python -B tools/replay.py
~~~

The length-17 check uses two independent exact sums. The table generator and its five- and six-message checks have separate fixtures. The all-length analysis is subject to the qualifications above.

## Interpretation

The exact counterexample uses six equiprobable messages. Both direct projection enumeration and inclusion–exclusion give the stated gap. The arbitrary-length reduction is a separate proposed argument. In particular the witness does not establish Conjecture 54 or the optimum over nonlinear codes at every length. Compare the 2014 Final Report, Theorem 55 and the discussion following (223). A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/finite.py](tools/finite.py)
- [tools/local_proof.py](tools/local_proof.py)
- [tools/replay.py](tools/replay.py)

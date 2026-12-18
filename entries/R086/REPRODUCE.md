# Reproducing CC-01-R086 · Two limiting behaviors for four-state discrimination

[Entry](README.md) · [Evidence](EVIDENCE.md)

## Integrity and mathematical checks

Run the following commands from this directory with Python 3.11 or later and assertions enabled. The first checks files and links. The second runs the designated tests on isolated copies.

~~~sh
python -B verify.py
python -B compute.py
~~~

[Independent calculation](tools/independent.py) — Checks finite stopping indices against geometric lower and upper envelopes with rational gaps. This check concerns the specified identities or finite cases. The extent of the general claim is given in the manuscript.

Use Python 3.11 or later to run `python -B verify.py` from this directory. The integrity check validates the local manifest and parses Python and JSON files.

[Program and data index](code/INDEX.md)

Run `python -B compute.py` to execute these checks on temporary copies.

~~~text
python -B tools/independent.py
~~~

## Interpretation

Compare Han, Theorem 7 on page 8. Preserve both the changed priors and changed axes. A difference of the two separable optimum values would not be a lower bound on either local gap. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Additional tests in the computation command

Both interval replays read the 77-row rational table. They check the pruning inequalities and all sign and swap images. The proof of the stopping-time reduction is analytic.

- [pe_four_prune.py](code/pe_four_prune.py)
- [pe_four_orbit_check.py](code/pe_four_orbit_check.py)

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/independent.py](tools/independent.py)
- [tools/additional.py](tools/additional.py) runs [code/pe_four_prune.py](code/pe_four_prune.py), [code/pe_four_orbit_check.py](code/pe_four_orbit_check.py)

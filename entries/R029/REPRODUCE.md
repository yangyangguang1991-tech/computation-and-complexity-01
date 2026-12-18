# Reproducing CC-01-R029 · Smallest order beating a coloring template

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
python -B tools/finite.py
python -B tools/replay.py
~~~

## Interpretation

The catalogue contains 215 critical graphs. For row budgets ten, eleven and twelve the numbers of normalized fixed-edge representatives are 1, 4 and 10. The reported search size is 4,697,164 nodes. Distinguish the reference graph data from the generated search inputs. A finite test establishes only the identities or cases it actually checks. The general arguments and hypotheses are in the reading copy.

## Full enumeration and independent comparisons

The proof and the designated tests run without any external graph tables. To regenerate the full small-graph list, run the following commands from this entry with Node.js and Python. The first command compares the generated JSON data with the packaged list in memory.

~~~sh
python -c "import json, pathlib, subprocess; generated=subprocess.check_output(['node','code/generate_critical.cjs','10']); assert json.loads(generated)==json.loads(pathlib.Path('code/anchor_critical.json').read_bytes())"
node code/check_anchor_catalogues.cjs
~~~

The generator extends representatives of the 274,668 unlabelled graphs of order nine. The last command checks pairwise nonisomorphism, chromatic thresholds, edge criticality and the covering search on the generated list. It also checks two eleven-vertex witnesses. Compare its JSON output with [the expected counts](code/anchor_catalogue_checks.json).

For a separate comparison with published catalogues, put the ten files listed under the field **raw_data_urls** in [the source record](code/anchor_reference_graphs.json) in one directory, preserving their names and original bytes. Supply the path as the last argument. This comparison is optional.

~~~sh
node code/check_anchor_catalogues.cjs /path/to/catalogues
~~~

The program authenticates the files against the recorded SHA-256 digests before parsing them as data. It reads 338 order-ten graphs from Royle’s table. After restricting both catalogues to the noncomplete edge-critical graphs of chromatic number at least five, it matches all 187 order-ten graphs in each catalogue to the local list up to isomorphism. It also checks both cited eleven-vertex examples against the graph6 records. No step downloads or executes an external file.

## Typesetting

Use a temporary copy for compilation. Run XeLaTeX at least twice and repeat until cross-references stabilize on article.tex with shell escape disabled. The [page map](EVIDENCE.md) specifies the engine for each supporting TeX file. Typeset each from its own directory with the same precautions. Each supporting paper has an independent LaTeX source and a local bibliography where applicable. The PDF reading copy combines these documents in the order shown in the page map.

## Regenerating the graph catalogue

In a temporary copy of the entry, run the generator from the entry root with Node.js. The size argument includes order ten. The second argument names a fresh output file.

~~~sh
node code/generate_critical.cjs 10 regenerated.json
~~~

Compare the generated critical graphs with the archived input by their canonical labels. The order-nine parent catalogue has 274,668 classes. The filter through order ten retains 215 critical graphs.

## Registered checks

[compute.py](compute.py) invokes the following checks in isolation.

- [tools/finite.py](tools/finite.py)
- [tools/replay.py](tools/replay.py)

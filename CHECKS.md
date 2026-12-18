# Verification and reproduction

Run the following in the repository root using Python 3.11 or later.

~~~sh
python -B verify.py
~~~

This compares the volume and entry inventories, the listed digests, source paths, local documentation links and catalog fields. The volume contains 499 TeX sources and 3,438 pages in entry reading copies. Identical supporting papers appear under each entry that needs them.

Each entry has its own verifier. From the entry folder run the following commands with assertions enabled.

~~~sh
python -B verify.py
python -B compute.py
~~~

There are 160 designated test programs across the 125 entries. A program may check several finite statements. The command works on temporary copies. Consult the local reproduction notes for dependencies such as Node.js, NumPy and pypdf. Optional searches have separate requirements. An integrity check or a successful numerical replay does not establish a general theorem or priority.

## Manuscripts

The article and each supporting paper compile independently. [Source checks](SOURCE-CHECKS.json) lists the source digests. Use the engine named in each page map, from the corresponding source directory in a scratch copy. Disable shell escape. Make at least two passes, repeating until cross-references stabilize. Rebuilt PDF bytes can vary with the engine, fonts and library versions.

[Catalog](CATALOG.md) · [Test map](listing-checks.json) · [Entry checklist](review-index.csv)

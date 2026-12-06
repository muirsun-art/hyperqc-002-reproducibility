# HyperQC-002: proof source code — PUBLICATION STAGING COPY ONLY

STATUS: PRIVATE. The research founder has authorized future public disclosure on 2026-12-06, but rights and public deposition are **not** complete. This candidate archive is **not yet an active MIT-licensed distribution**. No DOI exists.

Planned release: eligible original source code under MIT, after rightsholder and third-party rights checks. Corresponding author: Zhaolong Sun, Independent Researcher, ORCID https://orcid.org/0009-0009-3996-1953 . The author and AI systems contributed at different stages; AI systems developed much of the implementation and proof-verification machinery. No claim of human line-by-line proof review, Lean formalization, or external peer review is made.

## Scientific scope

A fixed Band–Shapira–Smilansky Kirchhoff quantum-tree pair and Bolte–Kerner same-edge two-boson contact. The published-candidate theorem certifies `Q(s,0)>0.0003174` and `dQ/ds(s,0)<-0.0003` on `s ∈ [1/2,3]`. The weak-contact full-spectra corollary holds only on an existential near-diagonal strip, not globally.

## Compatibility / prerequisites

This source-only archive comprises the exact **24 code files** from RC2 frozen evidence. The **19 data files** are in the separate proof-data archive. Merge both ZIP payloads into the same directory before running. Core proof arithmetic uses Python fractions/Fraction. For some supplementary/diagnostic paths, third-party Python packages `mpmath`, `sympy`, `numpy`, `scipy` may be required; those packages are not bundled. The second interval engine is not mathematically independent in every arithmetic subroutine. Use CPython 3.12+ as in RC2.

## Re-run core proof (CPU-intensive; execute in a copied working directory)

On a POSIX shell, from merged root:

```sh
cd engines/direct02
python -O EXT13_PRECONDITIONS.py
START_CELL=0 END_CELL=5 python -O verify_taylor_cover.py
START_CELL=5 END_CELL=10 python -O verify_taylor_cover.py
START_CELL=10 END_CELL=15 python -O verify_taylor_cover.py
START_CELL=15 END_CELL=20 python -O verify_taylor_cover.py
START_CELL=20 END_CELL=26 python -O verify_taylor_cover.py
python -O assemble_certificate.py
cd ../direct03
python -O verify_full_monotonicity.py
cd ../second16
bash run_all.sh
```

**Important:** The interval certificate assembler only assembles precomputed data; it does not by itself regenerate the full continuous-interval proof. Execute the full engine cell calculations. The use of Python `-O` corresponds to the frozen replay conditions; RC2 repaired explicit failure checks where needed, but an independent code audit remains valuable. Do not rely on code and sample table alone as a formal proof-assistant certificate.

## Publication / citation

The frozen private RC2 original source ZIP has SHA-256 `488a9b2e26835781f8ebd0c92985d3765e5ddacfe63952b03cfc692e3368a3ad`. The 24 included source files have the same byte-level SHA-256 as the rights matrix. The manuscript itself has not been submitted. The correct public repo URL, Zenodo record, and DOI must be filled in only after they actually exist.

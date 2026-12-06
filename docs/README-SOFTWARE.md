# HyperQC-002 — Source programs and reproduction guide

**License:** original source files under `engines/` are offered under the MIT
License, as specified by [../LICENSE](../LICENSE) and
[../LICENSES.md](../LICENSES.md). This is a **public GitHub repository** as of 2026-12-06:
https://github.com/muirsun-art/hyperqc-002-reproducibility .
There is currently no Zenodo DOI.

**Origin:** 24 original code files generated with substantial AI assistance
for independent HyperQC-002 research on 2026-12-05 and 2026-12-06.
Provenance affirmed by Zhaolong Sun; there has been no independent legal rights audit.
No third-party software dependencies are bundled.

The claimed result applies to a fixed BSS Kirchhoff quantum-tree pair with
Bolte–Kerner same-edge two-boson contact interactions. The numerical interval
certificates support `Q(s,0)>0.0003174` and
`dQ/ds(s,0)<-0.0003` over `s ∈ [1/2,3]`; the full-spectra
corollary is local and perturbative, not global.

## Environment

CPython 3.12+. The core proof uses exact Python rational/Fraction
arithmetic; optional auxiliary/diagnostic programs may need `mpmath`,
`sympy`, `numpy` and `scipy`, which are not bundled.
These calculations are CPU-intensive. The second interval engine
does not have independent arithmetic subroutines in every component.

## Rerun instructions

From the cloned repository root, on a POSIX shell:

```bash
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

The assembler reads certificates and does **not** by itself verify the
continuous-interval cover. Perform actual cell computations. Python
`-O` matches the frozen replay; explicit failure checks were repaired
in RC2, but independent code audit remains warranted.

All 24 source and 19 certificate files are present in the same repository,
so no ZIP extraction/merging step is required.

The original frozen RC2 ZIP SHA-256:
`488a9b2e26835781f8ebd0c92985d3765e5ddacfe63952b03cfc692e3368a3ad`.
The full original file SHA-256 manifest is in `docs/`.
This material is **not** external peer review or a formally machine-checked proof.
The associated manuscript has **not** been submitted to a journal.

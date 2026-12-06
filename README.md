# HyperQC-002 — Reproducibility materials

**Status: public reproducibility repository; MIT code and CC0-1.0 data, no archival DOI yet.**

This repository contains 24 original proof/reproduction source files and 19
machine-readable interval-arithmetic certificate files supporting a
model-specific quantum-graph/two-boson contact-interaction result.

## File organization

- `engines/direct02/`: original interval-bound engine and certificates for
  the continuous diagonal contact-slope inequality (26 closed cells).
- `engines/direct03/`: derivative/monotonicity engine and certificates
  (27 closed cells).
- `engines/second16/`: independent 16-vertex graph representation and
  second interval certificate route (30 closed cells).
- `docs/`: reproduction instructions, provenance, and frozen RC2
  SHA-256 file manifests.

**Provenance:** The author confirms that all 43 research files were generated
specifically for this independent project over 5–6 December 2026 with
extensive AI implementation, certificate generation, derivation drafting,
verification and manuscript assistance. No work was knowingly copied
from a former institution or third-party codebase. This provenance
attestation does not substitute for an independent license audit.

## Licensing

- **Original code (24 files; `.py` and `.sh` under `engines/`): MIT License**
  — see [LICENSE](LICENSE).
- **Original certificates (19 files; `.csv` and `.json` under `engines/`):
  CC0 1.0 Universal dedication** — see
  [LICENSE-DATA-CC0.md](LICENSE-DATA-CC0.md).
- Repository-authored documentation: MIT. External Python libraries remain
  the property of their licensors and are **not bundled**.
- Exact file and legal coverage: [LICENSES.md](LICENSES.md).

**Public release verified on 2026-12-06:** [GitHub repository](https://github.com/muirsun-art/hyperqc-002-reproducibility).
No Zenodo deposit or archival DOI has been registered. GitHub commit history
records the release files, but GitHub is not a substitute for a persistent DOI archive.

## Precise scientific scope

The result concerns a fixed Band–Shapira–Smilansky (BSS) isospectral
metric quantum-tree pair with Bolte–Kerner same-edge two-boson
contact interactions. Certified strict inequalities for
`s ∈ [1/2, 3]` are reported as
`Q(s,0) > 0.0003174` and `∂_s Q(s,0) < -0.0003`.
The resulting spectral distinction is **local, for sufficiently weak
contact and sufficiently small nonzero edge-length perturbation**,
not a global/all-couplings claim.

These computational certificates and AI-assisted internal reviews
are **not** human peer review or a Lean/Coq machine-checked proof.

## Supplemental 104-count inertia check

A historical independent **full 16-vertex** Dirichlet-to-Neumann audit (26 centers × 2 graphs × 2 frequency endpoints) is now reproducible from the public sources:

```sh
python -B verification/inertia_104_fullgraph.py
```

See [verification/README.md](verification/README.md) for exact input hashes, historical provenance, matching replay log, the non-optimized Python requirement, and mathematical limitations. This is **one extra auxiliary program and its replay record**, separate from the frozen original set of **24 programs and 19 certificate-data files**. The original manifests and SHA-256 values were not changed. Inertia counts at 26 centers do **not** replace the continuous proof certificates.

## Reproduction

For the full procedure, trusted-code assumptions, prerequisites and
CPU-intensive rerun steps, see [docs/README-SOFTWARE.md](docs/README-SOFTWARE.md)
and [docs/README-CERTIFICATES.md](docs/README-CERTIFICATES.md).
The certificates and scripts are already collocated in this repository;
there is no need to merge two separately downloaded ZIP archives.

For example, from the repository root after installing the environment
described in the docs:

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

The assembler alone does **not** regenerate the interval proof.
Run the full cell calculations. Long calculations may require substantial
CPU time. The frozen RC2 source archive SHA-256 was
`488a9b2e26835781f8ebd0c92985d3765e5ddacfe63952b03cfc692e3368a3ad`;
the exact included source/data file hashes are in the manifests.

## Researcher and disclosure

**Zhaolong Sun**, Independent Researcher  
ORCID: https://orcid.org/0009-0009-3996-1953  
Correspondence: muirsunzl@gmail.com

AI systems produced much of the implementation and certificate machinery
and substantially assisted derivations, cross-checks and manuscript drafting.
The research direction, factual provenance assertion, licensing decisions
and final human authorship responsibility are those of Zhaolong Sun.

No journal submission or publication of the manuscript is implied by
this software/data repository.

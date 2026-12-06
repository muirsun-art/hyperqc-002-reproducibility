# Auxiliary 16-vertex spectral-inertia audit: 104 exact counts

This directory publishes the previously archived, independently implemented full-graph Dirichlet-to-Neumann (DtN) inertia test. It is **auxiliary finite evidence**, NOT a substitute for the full 26-/27-/30-cell continuous-parameter certificates.

## What is actually checked

At each of the **26** cell midpoints from the original contact-slope certificate, the program computes the negative inertia of the **full 16 x 16 DtN matrix** for both BSS graphs at the two rational endpoints of a candidate first-root strip. Thus 26 midpoints x 2 graphs x 2 endpoints = **104 exact interval-certified inertia counts**. In the order (graph I lower, graph I upper, graph II lower, graph II upper), every tuple must be **(1, 2, 1, 2)**. The count includes the zero mode.

The checker assembles all 15 physical edges; it does not import the original seven-hub reduction. It evaluates trigonometric enclosures using exact rational arithmetic and outward rounding to a 10^48 grid, and performs interval Schur/Gaussian elimination with nonzero-pivot checks. However, it **shares candidate-root coefficients and strip widths with the original certificate**: it is independent in graph representation and calculation, not in all inputs or mathematical assumptions.

In addition, the program checks 26 parent-band Dirichlet-pole guards; its conservative minimum-pivot-distance summary, floored after multiplication by 10^20, is 111565.

## Run from repository root

```sh
python -B verification/inertia_104_fullgraph.py
```

Python 3.12+ standard library; no additional package is required. Run **without -O/-OO**: the historical script uses Python assertions as proof checks. The public adaptation explicitly rejects optimized execution. Compare the entire output with [INERTIA_104_REPLAY.log](INERTIA_104_REPLAY.log), including all 26 tuples and two final summary lines.

Inputs already present in this repository, unchanged from the original 43-file release:

| Input | SHA-256 |
| --- | --- |
| `engines/direct02/ROOT_POLYNOMIAL_CANDIDATES.json` | `1f9be5bb00d0e5456b9f950272fa72445ad11f7f1ab7c3d12412faa92cb8feff` |
| `engines/direct02/FULL_DIAGONAL_Q_26_CELL_CERTIFICATE.csv` | `94865a2de514dca87cd8d68ddbd8a0b17b2b7408f98ef11351812fcc93bf8b7d` |

The log is an output record, not a trusted proof certificate. Mathematical conclusions remain conditional on the source algorithm, the certified input, and the DtN inertia theorem.

## Original source and adaptation

The original 2026-12-05 audit archive `HYPERQC-002-DIRECT-AUDIT_Director-Review.zip` has SHA-256 `a157048a39efde66476c3f3a96a08299710566db8ce7873c838cd417e4cbcc19`; its original `independent_inertia.py` has SHA-256 `813d96696e8f6a4d686817db19cbfc51a1855aa43a56f365024baee32c7e685f`.

The publicly included script changes **only two things**: the relative input folder is mapped from `input_2` to `engines/direct02`, and an early guard makes optimized Python fail. All other mathematical code remains unchanged. The local 2026-12-06 replay returned exit 0 and matched the historical log after newline normalization. Two negative tests separately confirmed rejection under `-O` and rejection of a malformed input column. The local replay used Python 3.13.5.

**Scope restriction:** these 104 finite counts help check first-positive-root identity at 26 cell centers. They do not, by themselves, establish continuation between centers, a spectral gap on the entire domain, the signs of Q or dQ/ds, or human peer review. Those require the separate continuum certificates and mathematical arguments. No historical code or certificate was replaced, and the frozen source/data SHA-256 manifests remain unchanged.

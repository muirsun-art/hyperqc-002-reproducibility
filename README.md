# HyperQC-002 — Reproducibility materials

**Status: private staging, not publicly released.** This repository contains research code and machine-readable interval-arithmetic certificates for a model-specific quantum-graph/two-boson contact-interaction study.

## Contents

- `engines/direct02/`: first interval certificate engine for the continuous diagonal contact-slope bound (26 closed cells).
- `engines/direct03/`: certified derivative and monotonicity calculations (27 closed cells).
- `engines/second16/`: independently constructed 16-vertex graph representation and second interval-certificate route (30 final closed cells).

**Expected research payload:** 24 source-code files and 19 certificate-data files, carried over byte-for-byte from the privately frozen RC2 evidence archive. Supporting source/data manifests and documentation appear under `docs/`.

The files are published to this **private repository only** for internal staging and provenance review. The project founder has authorized eventual public distribution of this specific 43-file research payload, but the copyright and third-party reuse clearance has **not** been completed for all items. **No MIT or CC0 license is currently effective**; proposals inside `docs/` do not grant a license. Do not redistribute or claim a public deposit/DOI until the legal review and actual publication are completed.

## Scope and scientific claims

The candidate mathematical result is specialized to the Band–Shapira–Smilansky (BSS) isospectral metric quantum trees with Bolte–Kerner same-edge two-boson contact interactions. Certified inequalities on `s ∈ [1/2, 3]` are reported as `Q(s,0) > 0.0003174` and `∂_s Q(s,0) < -0.0003`. An analytic-perturbative argument implies a *local*, uniform weak-contact difference in the full multiplicity-counted two-boson spectra. No arbitrary-coupling or global uniqueness claim is made.

The project's independent recomputations and AI-assisted internal reviews are **not human peer review** or a machine-checked formal proof. See the working manuscript for precise hypotheses, trusted-code limits, and completeness criteria.

## Authorship and contact

Zhaolong Sun · Independent Researcher · [ORCID 0009-0009-3996-1953](https://orcid.org/0009-0009-3996-1953) · muirsunzl@gmail.com.

AI systems substantially assisted with derivation drafts, implementation, interval certificates, recomputation and manuscript writing. Human authorship and final publication approval remain separate.

## Pending steps

1. Verify legal rights in the 24 code and 19 data files.
2. Once cleared, activate an accurate MIT license for eligible code and CC0-1.0 dedication for eligible certificate data, with unambiguous file coverage.
3. Re-run and independently verify release manifests and reproduction instructions.
4. Explicitly change repository visibility / archive in Zenodo, then record real URLs and DOIs.
5. Separately approve the manuscript; no journal submission is implied by this repository.

Repository initialized on 2026-12-06 for private staging.
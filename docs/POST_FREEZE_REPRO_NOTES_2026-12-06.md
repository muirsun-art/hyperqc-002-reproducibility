# HyperQC-002 — post-freeze reproducibility and release notes

The 24 original proof source files and 19 original certificate-data files are frozen at commit 6156250e0dfec844a3cbefa5b8f8776a9db4e041. The present additive maintenance commit does not alter those 43 files or their byte-level SHA-256 digests.

## Complete verification order

1. Run python verification/primary_proof_preflight.py from the repository root. This checks 43 original SHA-256 values, 8 primary cone anchors, 4 matching diagonal second-engine anchors, and the exact EXT13 inertia and connected-cone prerequisites.
2. Run the 26-cell direct02 computations and assemble_certificate.py, following the original repository README.
3. Run the 27-cell direct03 derivative verifier. The derivative proof depends on the hash-verified prior 26-cell certificate and must not be presented as a self-standing proof.
4. Run python verification/replay_second16_isolated.py --stage /path/to/new/nonexistent/stage . This stages source and candidate inputs in an empty directory, runs the frozen 16-vertex engine, compares the final 30-cell CSV against its exact published SHA-256, and injects forged-Q and missing-subcell failures into fresh outputs. Requires bash, mpmath and sympy for the full adversarial test script; the main rational interval arithmetic uses Python standard-library integers and fractions.
5. The auxiliary 104-count script verification/inertia_104_fullgraph.py consumes the direct02 root candidates and 26-cell CSV, not second16 output. It must be executed without Python -O and only checks selected midpoint inertia counts, not the continuous bounds.

Do NOT replay the original engines/second16/run_all.sh inside a directory containing both old and new REFINED_*.json records. The frozen checker globs all matching records and can mask a missing-subcell injection after such a mixed replay. The isolated additive wrapper removes that ambiguity. The frozen core source files are intentionally left unchanged.

## Trusted computing base and audit scope

The certificate chain assumes sound DtN/Schur mathematics, rational/integer semantics, interval/Taylor and trigonometric remainder formulas, strict nonzero pivot guards, normalization checks, root identification, and exact sign comparisons. H2/H3 pole/pivot/norm checks can fail at runtime but do not have dedicated minimum-margin columns in the frozen CSV artifacts. The first-pole component is determined by a connected certified root strip with strictly nonzero pole denominators and a midpoint bracket lying below the first pole. The normalization denominator is a nonnegative square integral; certified exclusion of zero therefore implies strict positivity.

Two implementations share candidate-root data, some anchor frequencies, foundational mathematical lemmas, and Python arithmetic; they are not independent formal proof bases. Auxiliary numeric spot-checks and 104 mid-point inertia counts do not replace continuous parameter certification. This is not an independent human peer review or proof-assistant formalization.

## Byte-level integrity and archiving

On Windows use git -c core.autocrlf=false clone for the historical frozen commit. The new root .gitattributes uses * -text so future checkouts preserve raw bytes and published SHA values. Run python verification/verify_release_manifest_sha256.py to check exact SHA-256 values. The frozen diagnostic FULL16_ATTEMPT.json has nondeterministic wall-clock seconds; the accepted FULL_SECOND_ENGINE_CELLS.csv is deterministic.

The original commit and its 43 original SHA-256 values remain the primary provenance reference. A Zenodo DOI must not be stated until a real archival record has been published; separate the software's MIT license and certificate data's CC0 dedication from the research manuscript's rights.

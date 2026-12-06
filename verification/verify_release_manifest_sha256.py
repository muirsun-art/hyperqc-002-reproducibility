"""Check exact raw bytes of frozen original 24+19 files against two published CSV manifests.
Only a transport/integrity check; not a verification of the mathematical proof.
Usage: python verification/verify_release_manifest_sha256.py
"""
from pathlib import Path
import csv
import hashlib
import sys

ROOT=Path(__file__).resolve().parents[1]
MANIFESTS=[ROOT/'docs/SOURCE_SHA256_RELEASE_CANDIDATE.csv',ROOT/'docs/DATA_SHA256_RELEASE_CANDIDATE.csv']
errors=[]; count=0
for manifest in MANIFESTS:
    if not manifest.is_file():
        errors.append(f'MISSING MANIFEST: {manifest}');continue
    with manifest.open(newline='',encoding='utf-8') as f:
        records=list(csv.DictReader(f))
    for row in records:
        rel=row.get('path','').strip()
        expected=row.get('sha256','').lower().strip()
        if not rel or len(expected)!=64:
            errors.append(f'BAD MANIFEST ENTRY: {manifest.name}: {rel!r}');continue
        p=ROOT/rel
        if not p.is_file():
            errors.append(f'MISSING: {rel}');continue
        actual=hashlib.sha256(p.read_bytes()).hexdigest()
        count+=1
        if actual!=expected:
            errors.append(f'SHA-256 MISMATCH: {rel}: actual={actual}; expected={expected}')
if count != 43:
    errors.append(f'EXPECTED 43 FROZEN FILES, SAW {count}')
print(f'Original-source/data raw-byte SHA256 checks: {count} files; errors: {len(errors)}')
for e in errors:print('ERROR:',e,file=sys.stderr)
raise SystemExit(bool(errors))

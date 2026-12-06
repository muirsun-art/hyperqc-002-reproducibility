#!/usr/bin/env python3
"""Additive H1 and frozen-file prerequisite gate for a complete primary replay.
Usage from repo root: python verification/primary_proof_preflight.py
Only preconditions; a complete 26/27-cell mathematical replay must still be run.
"""
from pathlib import Path
import subprocess,sys
ROOT=Path(__file__).resolve().parents[1]
JOBS=[
 ([sys.executable,'verification/verify_release_manifest_sha256.py'],ROOT),
 ([sys.executable,'verification/check_anchor_constants.py'],ROOT),
 ([sys.executable,'-O','EXT13_PRECONDITIONS.py'],ROOT/'engines'/'direct02'),
]
for cmd,cwd in JOBS:
    if not cwd.exists():raise SystemExit(f'MISSING: {cwd}')
    print('RUN',cmd,'CWD',cwd,flush=True)
    ret=subprocess.run(cmd,cwd=cwd,check=False)
    if ret.returncode:raise SystemExit(f'FAIL precondition exit={ret.returncode}: {cmd}')
print('PASS: SHA manifest, exact anchor-data equality, and EXT13 cone/inertia prerequisites')
print('SCOPE: preflight only; independently execute 26 and 27 full-cell verifiers afterward')

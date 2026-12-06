#!/usr/bin/env python3
"""Safe additive replay of the FROZEN second16 engine, without stale refinements.

- Never mutates the historical 43 frozen source/data files.
- Always stages a newly empty directory and permits only source .py/.sh and
  UNTRUSTED_ROOT_CANDIDATES.json as initial inputs.
- Runs the original run_all.sh, verifies accepted 30-cell certificate bytes,
  then checks negative injections on the *generated* refinement file.

Usage (from a clone with Python mpmath/sympy available):
 python verification/replay_second16_isolated.py --stage /tmp/hyperqc_second16_fresh
The stage directory MUST NOT EXIST. Nonzero exit on any failure.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT=Path(__file__).resolve().parents[1]
SOURCE=ROOT/'engines'/'second16'
CERT_SHA='668e7b68ded79987a5d383e7dd2829475a9bfb2ac74be09721067a338408467d'
REFINEMENT='REFINED_1_0_1_3_4.json'
PARENTS=(0,1,3,4)

def stage_source(out:Path):
    if out.exists():
        raise RuntimeError(f'Refusing to reuse existing stage: {out}')
    out.mkdir(parents=True)
    files=[x for x in SOURCE.iterdir() if x.is_file() and (x.suffix in {'.py','.sh'} or x.name=='UNTRUSTED_ROOT_CANDIDATES.json')]
    required={'run_all.sh','check_complete_cover.py','negative_inject.py','refine_cover.py',
              'full_16vertex_taylor_engine.py','independent_16vertex_interval.py',
              'UNTRUSTED_ROOT_CANDIDATES.json'}
    missing=required-{x.name for x in files}
    if missing:raise RuntimeError(f'Missing frozen source inputs: {sorted(missing)}')
    for f in files:shutil.copy2(f,out/f.name)
    assert_no_stale(out,allow_generated=False)
    return [x.name for x in files]

def assert_no_stale(stage:Path,allow_generated:bool):
    found={x.name for x in stage.glob('REFINED_*.json')}
    want={REFINEMENT} if allow_generated else set()
    if found!=want:raise RuntimeError(f'Unexpected refinement files: {sorted(found)}; expected {sorted(want)}')

def run_check(stage:Path):
    proc=subprocess.run([sys.executable,'-O',str(stage/'check_complete_cover.py')],cwd=stage,
                        env={**os.environ,'PYTHONPATH':str(stage)},text=True,capture_output=True)
    return proc

def assert_negative_injections(stage:Path):
    import copy
    with tempfile.TemporaryDirectory(prefix='hyperqc_second16_negative_') as t:
        base=Path(t)
        for case in ('forged_q','missing_subcell'):
            sub=base/case
            shutil.copytree(stage,sub,ignore=shutil.ignore_patterns('__pycache__'))
            if case=='forged_q':
                p=sub/'FULL16_ATTEMPT.json';rows=json.loads(p.read_text())
                targets=[x for x in rows if x.get('status')=='PASS']
                if not targets:raise RuntimeError('No PASS parent records to inject')
                targets[-1]['q_lower_num']='0';p.write_text(json.dumps(rows,indent=2)+'\n')
                expected='Q sign threshold failed'
            else:
                p=sub/REFINEMENT;rows=json.loads(p.read_text())
                targets=[(i,x) for i,x in enumerate(rows) if int(x.get('parent',-1))==0]
                if len(targets)!=2:raise RuntimeError(f'Expected two parent-0 subcells; got {len(targets)}')
                remove_idx=max(targets,key=lambda pair:__import__('fractions').Fraction(pair[1]['lo']))[0]
                rows.pop(remove_idx);p.write_text(json.dumps(rows,indent=2)+'\n')
                expected='missing right subcell'
            res=run_check(sub)
            if res.returncode==0 or expected not in (res.stderr+res.stdout):
                raise RuntimeError(f'Negative injection {case} not rejected as expected; '
                                   f'exit={res.returncode}; output={(res.stderr+res.stdout)[-700:]}')
            print(f'PASS: {case} rejected by frozen checker under python -O',flush=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--stage',type=Path,required=True,help='a NEW, nonexistent directory')
    args=ap.parse_args()
    out=args.stage.expanduser().resolve()
    copied=stage_source(out)
    print(f'STAGED {len(copied)} source and untrusted-candidate files in {out}',flush=True)
    import mpmath,sympy
    print('test dependencies:',f'mpmath {mpmath.__version__}',f'sympy {sympy.__version__}',flush=True)
    if shutil.which('bash') is None:raise RuntimeError('bash is required for original run_all.sh')
    result=subprocess.run(['bash','run_all.sh'],cwd=out,env={**os.environ,'PYTHONPATH':str(out)},
                          text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    (out/'SAFE_WRAPPER_RUN.log').write_text(result.stdout)
    if result.returncode:raise RuntimeError(f'run_all.sh failed with exit={result.returncode}; '+result.stdout[-1200:])
    assert_no_stale(out,allow_generated=True)
    csv=out/'FULL_SECOND_ENGINE_CELLS.csv'
    actual=hashlib.sha256(csv.read_bytes()).hexdigest()
    if actual!=CERT_SHA:raise RuntimeError(f'30-cell exact CSV mismatch: {actual} != {CERT_SHA}')
    print(f'PASS: 30-cell final CSV SHA256 {actual}',flush=True)
    assert_negative_injections(out)
    print('PASS: isolated replay, final certificate, and both post-replay negative tests',flush=True)
if __name__=='__main__':main()

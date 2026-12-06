"""Fail-closed tests for the SECOND-ENGINE certificate assembly."""
import json,tempfile,shutil,subprocess,sys,os
from pathlib import Path
P=Path(__file__).parent
with tempfile.TemporaryDirectory(prefix='hyperqc2_negative_') as tmp:
 T=Path(tmp)
 for key in ['check_complete_cover.py','FULL16_ATTEMPT.json','SPECTRAL_GAP_16VERTEX_CERTIFICATE.json','UNTRUSTED_ROOT_CANDIDATES.json']:
  shutil.copy2(P/key,T/key)
 for x in P.glob('REFINED_*.json'):shutil.copy2(x,T/x.name)
 ref=json.loads((T/'FULL16_ATTEMPT.json').read_text())
 mutated=json.loads(json.dumps(ref));mutated[-1]['q_lower_num']='0'
 (T/'FULL16_ATTEMPT.json').write_text(json.dumps(mutated))
 env=dict(os.environ,PYTHONPATH=str(P))
 run=subprocess.run([sys.executable,'-O',str(T/'check_complete_cover.py')],env=env,capture_output=True,text=True)
 if run.returncode==0 or 'Q sign threshold failed' not in run.stderr:raise SystemExit('FAIL: forged Q accepted')
 print('PASS: forged Q=0 lower bound rejected under python -O')
 (T/'FULL16_ATTEMPT.json').write_text(json.dumps(ref))
 frag=next(T.glob('REFINED_1_0.json'))
 rows=json.loads(frag.read_text());frag.write_text(json.dumps(rows[:-1]))
 run=subprocess.run([sys.executable,'-O',str(T/'check_complete_cover.py')],env=env,capture_output=True,text=True)
 if run.returncode==0 or 'missing right subcell' not in run.stderr:raise SystemExit('FAIL: certificate gap accepted')
 print('PASS: missing subcell interval rejected under python -O')
 print('NEGATIVE TESTS PASSED')

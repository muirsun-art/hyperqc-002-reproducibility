"""HYPERQC-002-DIRECT-03: continuous rigorous certificate of Q'(s,0) < -3/10000.

Requires the prior DIRECT-02 certified root table, whose SHA-256 is checked below.
All derivative intervals use outward-rounded integers, denominator 10**27.
No SciPy, mpmath, cloud service, unvalidated floating-point step, or fitted result
participates in the formal verification.  Source and algorithm are open to audit.
"""
from proof_checks import proof_require
import csv,hashlib,json,time
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
from fractions import Fraction as F
from check_subcells import compute as original_cell
from check_refined import compute as newton_refined_cell
from VERIFY_refined import G

HERE=Path(__file__).resolve().parent
CHECKS={
'FULL_DIAGONAL_Q_26_CELL_CERTIFICATE.csv':'94865a2de514dca87cd8d68ddbd8a0b17b2b7408f98ef11351812fcc93bf8b7d',
'ROOT_POLYNOMIAL_CANDIDATES.json':'1f9be5bb00d0e5456b9f950272fa72445ad11f7f1ab7c3d12412faa92cb8feff',
'taylor_model.py':'57c8a11cfec625e416bbebe86a43d35a26b23ef0b60c0da0677c07fd2823f249',
'VERIFY_refined.py':'374dfd97f06dc9a1aaa48501d54f0583720e5b4a2198d08c430100bd39122892',
'verify_taylor_cover.py':'d7a7186521833bcc8f512c69e7922cb853675cfce64e6a1761483ad71407a39c',
}
for fn,digest in CHECKS.items():
 actual=hashlib.sha256((HERE/fn).read_bytes()).hexdigest()
 proof_require(actual==digest, lambda: (('untrusted changed DIRECT-02 prerequisite',fn,actual)), location="verify_full_monotonicity.py:26")

with (HERE/'FULL_DIAGONAL_Q_26_CELL_CERTIFICATE.csv').open() as f:
    prior=list(csv.DictReader(f))
proof_require(len(prior)==26, location="verify_full_monotonicity.py:30")
proof_require(all(x['certified']=='PASS' and x['sturm_at_center_below']=='1' and x['sturm_at_center_above']=='2' and int(x['Q_lower_num'])>0 for x in prior), location="verify_full_monotonicity.py:31")

# 25 old cells can reuse their DIRECT-02 rigorously validated root strips;
# the first old cell is subdivided, with a new rigorously validated Newton
# correction to create much narrower root strips, checked as subsets of the old.
def job(task):
 typ,*p=task
 if typ=='parent':
    r=original_cell(p[0],verbose=False)
    method='parent_root_strip'
 else:
    r=newton_refined_cell(p[0],p[1],p[2],n=8,verbose=False)
    method='newton_verified_parent_containment'
 r['method']=method
 proof_require(r['CERTIFIED'], lambda: (('cannot certify negative derivative',r)), location="verify_full_monotonicity.py:45")
 proof_require(r['Qlo']>0, lambda: (('Q positivity bound failed',r)), location="verify_full_monotonicity.py:46")
 proof_require(r['Qprimehi'] < -3*G//10000, lambda: (('uniform derivative bound failed',r)), location="verify_full_monotonicity.py:47")
 return r

def main():
    tasks=[('split',0,'1/2','11/20'),('split',0,'11/20','3/5')]+[('parent',i) for i in range(1,26)]
    allrows=[];start=time.time()
    with ProcessPoolExecutor(max_workers=4) as exe:
     futs={exe.submit(job,t):t for t in tasks}
     for f in as_completed(futs):
        r=f.result();allrows.append(r)
        print('PASS',r['cell'],r['lo'],r['hi'],'Qprime_upper',r['Qprimehi'],'elapsed',int(time.time()-start),flush=True)
    allrows.sort(key=lambda r:F(r['lo']))
    proof_require(len(allrows)==27, location="verify_full_monotonicity.py:59")
    proof_require(F(allrows[0]['lo'])==F(1,2) and F(allrows[-1]['hi'])==F(3), location="verify_full_monotonicity.py:60")
    proof_require(all(F(a['hi'])==F(b['lo']) for a,b in zip(allrows,allrows[1:])), lambda: ('continuity coverage broken'), location="verify_full_monotonicity.py:61")
    max_upper=max(r['Qprimehi'] for r in allrows)
    min_lower=min(r['Qprimelo'] for r in allrows)
    proof_require(max_upper< -3*G//10000, location="verify_full_monotonicity.py:64")

    csvpath=HERE/'Q_PRIME_27_CLOSED_CELLS_CERTIFICATE.csv'
    fields=['cell','method','lo','hi','Qlo','Qhi','Qprimelo','Qprimehi','den','new_eta','parent_eta','root_derivative_min','residual','parent_strip_inclusion','CERTIFIED']
    with csvpath.open('w',newline='') as f:
     w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(allrows)
    summary={'verdict':'PASS','model':'BSS 2006 Fig1(c) Kirchhoff/BK boson same-edge contact','target':'Q_prime(s,0) negative for every s in [1/2,3]',
    'interval_count':len(allrows),'coverage':['1/2','3'],
    'Qprime_upper_num':str(max_upper),'Qprime_lower_num':str(min_lower),
    'denominator':str(G),'claimed_strict_upper':'-3/10000',
    'base_direct02_input_hashes':CHECKS,
    'csv_sha256':hashlib.sha256(csvpath.read_bytes()).hexdigest()}
    (HERE/'MONOTONICITY_SUMMARY.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n')
    print('CERTIFIED ALL:',len(allrows),'connected closed intervals; upper bound',F(max_upper,G),'< -3/10000',flush=True)
    print('OUTPUT_SHA256',summary['csv_sha256'],flush=True)

if __name__=="__main__":
    main()

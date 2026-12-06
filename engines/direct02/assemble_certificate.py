"""Checks 26 independently executed batch certificates, joins them, and hashes result.
This structural audit does not replace executing verify_taylor_cover.py.
"""
from proof_checks import proof_require
from pathlib import Path
from fractions import Fraction as F
import csv,hashlib,json
here=Path(__file__).resolve().parent
parts=[(0,5),(5,10),(10,15),(15,20),(20,26)]
rows=[]
for start,end in parts:
 path=here/f'CONTINUOUS_DIAGONAL_PROOF_{start:02d}_{end:02d}.csv'
 with path.open(newline='') as f: frag=list(csv.DictReader(f))
 proof_require(len(frag)==end-start, location="assemble_certificate.py:13")
 proof_require([int(x['cell']) for x in frag]==list(range(start,end)), location="assemble_certificate.py:14")
 rows.extend(frag)
proof_require(len(rows)==26, location="assemble_certificate.py:16")
cands=json.loads((here/'ROOT_POLYNOMIAL_CANDIDATES.json').read_text())['cells']
G=10**27
lower=[]
for i,x in enumerate(rows):
 proof_require(x['certified']=='PASS', location="assemble_certificate.py:21")
 proof_require(F(x['s_left'])==F(cands[i]['lo']) and F(x['s_right'])==F(cands[i]['hi']), location="assemble_certificate.py:22")
 proof_require(F(x['center'])==(F(x['s_left'])+F(x['s_right']))/2, location="assemble_certificate.py:23")
 proof_require(F(x['radius'])==(F(x['s_right'])-F(x['s_left']))/2, location="assemble_certificate.py:24")
 proof_require(x['common_denominator']==str(G), location="assemble_certificate.py:25")
 proof_require(x['k_deriv_sign']=='negative', location="assemble_certificate.py:26")
 proof_require(x['sturm_at_center_below']=='1' and x['sturm_at_center_above']=='2', location="assemble_certificate.py:27")
 lo,hi=int(x['Q_lower_num']),int(x['Q_upper_num'])
 proof_require(0<lo<=hi, location="assemble_certificate.py:29")
 lower.append(lo)
 eta=F(x['k_strip_radius_exact'])
 proof_require(F(int(x['k_deriv_abs_lower_num']),G)*eta>F(int(x['residual_abs_upper_num']),G), location="assemble_certificate.py:32")
 if i:proof_require(F(rows[i-1]['s_right'])==F(x['s_left']), location="assemble_certificate.py:33")
proof_require(F(rows[0]['s_left'])==F(1,2) and F(rows[-1]['s_right'])==F(3), location="assemble_certificate.py:34")
proof_require(min(lower)>F('0.0003174')*G, location="assemble_certificate.py:35")
out=here/'FULL_DIAGONAL_Q_26_CELL_CERTIFICATE.csv'
with out.open('w',newline='') as f:
 wr=csv.DictWriter(f,fieldnames=rows[0].keys());wr.writeheader();wr.writerows(rows)
manifest={
 'task':'HYPERQC-002-DIRECT-02',
 'scope':'a=1; b=c=s; 1/2<=s<=3; M_c-M_b=Q(s,0)',
 'result':'COMPUTER_ASSISTED_CERTIFICATE_Q_GREATER_THAN_0.0003174',
 'n_cells':len(rows),
 'certified_domain':['1/2','3'],
 'lower_bound_exact':str(F(min(lower),G)),
 'simplified_conservative_lower_bound':'0.0003174',
 'global_monotonicity_of_Q':'NOT_PROVED',
 'signed_joint_coupling_tube':'analytic_corollary_existence_only',
 'independent_external_audit':'PENDING',
 'files':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [here/'taylor_model.py',here/'VERIFY_refined.py',here/'verify_taylor_cover.py',here/'ROOT_POLYNOMIAL_CANDIDATES.json',out]+[here/f'CONTINUOUS_DIAGONAL_PROOF_{a:02d}_{b:02d}.csv' for a,b in parts]},
}
(here/'COMBINED_CERTIFICATE_SUMMARY.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n')
print('ALL PASSED 26 contiguous certified cells; rigorous Q lower bound',str(F(min(lower),G)))
print('strict simplified bound',manifest['simplified_conservative_lower_bound'])
print('full CSV SHA256',manifest['files'][out.name])

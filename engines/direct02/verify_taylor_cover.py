"""Pure-stdlib rigorous interval Taylor-model proof for Q(s,0)>0 on [1/2,3].

Independent approximation coefficients loaded from JSON are rational candidates, NOT assumptions.
This checker certifies Schur residual, monotone-in-k root isolation, 1st eigenvalue
identity, analytic eigenfunction and quartic-slope sign on every closed cell.
"""
from proof_checks import proof_require
import csv,json,time,hashlib,os
from fractions import Fraction as F
from pathlib import Path
import taylor_model as tm
from VERIFY_refined import count,cone_contains,I,G,Unresolved

DIR=Path(__file__).resolve().parent
input_data=json.loads((DIR/'ROOT_POLYNOMIAL_CANDIDATES.json').read_text())
proof_require(input_data['degree']==8, location="verify_taylor_cover.py:15")
cells=input_data['cells']
proof_require(len(cells)==26, location="verify_taylor_cover.py:17")
proof_require(F(cells[0]['lo'])==F(1,2) and F(cells[-1]['hi'])==F(3), location="verify_taylor_cover.py:18")
proof_require(all(F(cells[i]['hi'])==F(cells[i+1]['lo']) for i in range(len(cells)-1)), location="verify_taylor_cover.py:19")
start=int(os.environ.get("START_CELL","0"));end=int(os.environ.get("END_CELL",str(len(cells))))
proof_require(0<=start<end<=len(cells), location="verify_taylor_cover.py:21")
rows=[]
for num,c in enumerate(cells):
    if not(start<=num<end):continue
    t=time.time()
    lo,hi,center,r=map(F,(c['lo'],c['hi'],c['center'],c['radius']))
    proof_require((lo+hi)/2==center and (hi-lo)/2==r and r>0, location="verify_taylor_cover.py:27")
    proof_require(cone_contains(lo,hi,F(0),F(0)), lambda: (('not in certified U0-cone',num,lo,hi)), location="verify_taylor_cover.py:28")
    tm.init(n=8,r=r)
    s=tm.T.variable(center)
    khat=tm.T.series(tuple(F(a) for a in c['k_coefficient_decimals']))
    proof_require(khat.rng().lo>0, location="verify_taylor_cover.py:32")
    # Certified residual of first graph's Schur scalar at k=kp(s)
    R,M=tm.graph(s,tm.D.var(khat),0)
    rho=F(tm.bound(R.v.rng()),G)
    dr=R.d.rng()
    proof_require(dr.hi<0 or dr.lo>0, lambda: (('root pivot k-derivative sign failed',num,dr)), location="verify_taylor_cover.py:37")
    m0=F(min(abs(dr.lo),abs(dr.hi)),G)
    proof_require(m0>0 and rho>0, location="verify_taylor_cover.py:39")
    eta=3*rho/m0
    # Validate all |k-kp(s)| <= eta, including endpoints; derivative monotone there.
    kband=tm.T(khat.a,I.from_bounds(-eta,eta))
    RB,MB=tm.graph(s,tm.D.var(kband),0)
    dr2=RB.d.rng()
    proof_require(dr2.hi<0 or dr2.lo>0, lambda: (('strip derivative failed',num,dr2)), location="verify_taylor_cover.py:45")
    m1=F(min(abs(dr2.lo),abs(dr2.hi)),G)
    proof_require(m1*eta>rho, lambda: (('root strip does not bracket a root',num,m1*eta,rho)), location="verify_taylor_cover.py:47")
    # Each cell lies in certified U0, where first eigenvalue is isolated and simple.
    # At the center, this Schur scalar root is rigorously the first positive root.
    kleft=F(khat.a[0].lo,G)-eta
    kright=F(khat.a[0].hi,G)+eta
    proof_require(kleft>0, location="verify_taylor_cover.py:52")
    counts=(count((F(1),center,center),kleft),count((F(1),center,center),kright))
    proof_require(counts==(1,2), lambda: (('wrong eigenvalue identification',num,counts)), location="verify_taylor_cover.py:54")
    # Identified unique root continues throughout connected cell with no crossings in U0.
    _R,Q=tm.graph(s,kband,tm.D.var(0))
    bounds=Q.d.rng()
    proof_require(bounds.lo>0, lambda: (('quartic-slope sign failed',num,F(bounds.lo,G),F(bounds.hi,G))), location="verify_taylor_cover.py:58")
    record={
     'cell':num,'s_left':str(lo),'s_right':str(hi),'center':str(center),'radius':str(r),
     'residual_abs_upper_num':str(tm.bound(R.v.rng())),
     'k_strip_radius_exact':str(eta),'k_deriv_abs_lower_num':str(min(abs(dr2.lo),abs(dr2.hi))),
     'k_deriv_sign':'negative' if dr2.hi<0 else 'positive',
     'sturm_at_center_below':counts[0],'sturm_at_center_above':counts[1],
     'Q_lower_num':str(bounds.lo),'Q_upper_num':str(bounds.hi),'common_denominator':str(G),
     'certified':'PASS'
    }
    rows.append(record)
    print(f"CERT {num:02d} [{lo},{hi}] Q>[{float(F(bounds.lo,G)):.12g}] k-error<={float(eta):.3g} elapsed={time.time()-t:.2f}s",flush=True)

output=DIR/f'CONTINUOUS_DIAGONAL_PROOF_{start:02d}_{end:02d}.csv'
with output.open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
print('CERTIFIED SUBSET:',start,end,len(rows),'closed connected cells, min lower bound',float(F(min(int(a['Q_lower_num']) for a in rows),G)))
print('certificate_sha256',hashlib.sha256(output.read_bytes()).hexdigest())

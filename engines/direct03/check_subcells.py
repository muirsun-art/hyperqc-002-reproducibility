from proof_checks import proof_require
from fractions import Fraction as F
from pathlib import Path
import sys,json,time,math,csv
src=Path(__file__).resolve().parent
sys.path.insert(0,str(src));sys.path.insert(0,str(Path(__file__).resolve().parent))
import taylor_model as tm
from VERIFY_refined import I,G
from sparse_hessian import calc
C=json.loads((src/'ROOT_POLYNOMIAL_CANDIDATES.json').read_text())['cells']
with (src/'FULL_DIAGONAL_Q_26_CELL_CERTIFICATE.csv').open() as f:
    records=list(csv.DictReader(f))
def compute(idx,lo=None,hi=None,verbose=True):
    c=C[idx];lo=F(c['lo']) if lo is None else F(lo);hi=F(c['hi']) if hi is None else F(hi)
    proof_require(F(c['lo'])<=lo<hi<=F(c['hi']), location="check_subcells.py:14")
    center=(lo+hi)/2;r=(hi-lo)/2
    tm.init(n=8,r=r)
    s=tm.T.variable(center)
    a=list(map(F,c['k_coefficient_decimals']))
    delta=center-F(c['center'])
    b=[sum(a[j]*math.comb(j,i)*delta**(j-i) for j in range(i,9)) for i in range(9)]
    khat=tm.T.series(b)
    eta=F(records[idx]['k_strip_radius_exact'])
    kband=tm.T(khat.a,I.from_bounds(-eta,eta))
    q,qp,root=calc(s,kband)
    res={"cell":idx,"lo":str(lo),"hi":str(hi),"Qlo":q.rng().lo,"Qhi":q.rng().hi,
         "Qprimelo":qp.rng().lo,"Qprimehi":qp.rng().hi,"den":G,
         "CERTIFIED":qp.rng().hi<0,"root_kderiv":(root.k.rng().lo,root.k.rng().hi)}
    if verbose:print('cell',idx,'[',lo,hi,']','Qprime enclosure',float(F(res['Qprimelo'],G)),float(F(res['Qprimehi'],G)),'PASS' if res['CERTIFIED'] else 'INCONCLUSIVE',flush=True)
    return res
if __name__=='__main__':
    i=int(sys.argv[1]) if len(sys.argv)>1 else 0
    lo=F(sys.argv[2]) if len(sys.argv)>2 else None
    hi=F(sys.argv[3]) if len(sys.argv)>3 else None
    compute(i,lo,hi)

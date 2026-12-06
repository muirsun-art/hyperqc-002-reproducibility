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

def compute(idx,lo,hi,n=6, verbose=True):
    c=C[idx];lo=F(lo);hi=F(hi);proof_require(F(c['lo'])<=lo<hi<=F(c['hi']), location="check_refined.py:14")
    center=(lo+hi)/2;r=(hi-lo)/2
    tm.init(n=n,r=r)
    s=tm.T.variable(center)
    a=list(map(F,c['k_coefficient_decimals']))
    delta=center-F(c['center'])
    b=[sum(a[j]*math.comb(j,i)*delta**(j-i) for j in range(i,9)) for i in range(9)]
    tail=sum(abs(b[j])*r**j for j in range(n+1,9))
    khat=tm.T.series(b[:n+1]);khat=tm.T(khat.a,I.from_bounds(-tail,tail))
    eta_parent=F(records[idx]['k_strip_radius_exact'])
    st=time.time()
    # Perform a rigorously validated Newton correction to the approximate implicit root.
    R,M=tm.graph(s,tm.D.var(khat),0)
    dr=R.d.rng()
    proof_require(dr.hi<0 or dr.lo>0, lambda: ('initial derivative sign unverified'), location="check_refined.py:28")
    knew=khat-R.v/R.d
    RN,MN=tm.graph(s,tm.D.var(knew),0)
    dr2=RN.d.rng(); proof_require(dr2.hi<0 or dr2.lo>0, location="check_refined.py:31")
    rho=F(tm.bound(RN.v.rng()),G)
    m0=F(min(abs(dr2.lo),abs(dr2.hi)),G)
    eta_new=3*rho/m0
    kband=tm.T(knew.a,knew.e+I.from_bounds(-eta_new,eta_new))
    rb,mb=tm.graph(s,tm.D.var(kband),0)
    dr3=rb.d.rng()
    proof_require(dr3.hi<0 or dr3.lo>0, location="check_refined.py:38")
    m1=F(min(abs(dr3.lo),abs(dr3.hi)),G)
    proof_require(m1*eta_new>rho, lambda: (('root strip fails',m1*eta_new,rho)), location="check_refined.py:40")
    # The parent certificate supplies the unique first-eigenfrequency root.
    # New strip is contained in the previously validated k root strip.
    dif=(knew-khat).rng()
    proof_require(F(tm.bound(dif),G)+eta_new<eta_parent, lambda: (('new strip not contained in parent', float(F(tm.bound(dif),G)), float(eta_new), float(eta_parent))), location="check_refined.py:44")
    q,qp,root=calc(s,kband)
    proof_require(root.k.rng().hi<0 or root.k.rng().lo>0, location="check_refined.py:46")
    res={"cell":idx,"lo":str(lo),"hi":str(hi),"Qlo":q.rng().lo,"Qhi":q.rng().hi,
         "Qprimelo":qp.rng().lo,"Qprimehi":qp.rng().hi,"den":G,"new_eta":str(eta_new),
         "parent_eta":str(eta_parent),"root_derivative_min":str(m1),"residual":str(rho),
         "parent_strip_inclusion":True,"CERTIFIED":qp.rng().hi<0}
    if verbose:print('cell',idx,'[',lo,hi,']','Qprime upper',float(F(res['Qprimehi'],G)),'eta',float(eta_new),'time',int(time.time()-st),'PASS' if res['CERTIFIED'] else 'INCONCLUSIVE',flush=True)
    return res
if __name__=='__main__':
    idx=int(sys.argv[1]);lo=F(sys.argv[2]);hi=F(sys.argv[3]);n=int(sys.argv[4]) if len(sys.argv)>4 else 6
    compute(idx,lo,hi,n)

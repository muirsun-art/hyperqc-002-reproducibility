"""Adversarial diagnostics for second Taylor proof's arithmetic core.
These tests support but do not mathematically replace code-level soundness review.
"""
from fractions import Fraction as F
import random,math,json
import mpmath as mp
import sympy as sp
import full_16vertex_taylor_engine as en
from independent_16vertex_interval import B,SCALE,sincos
rng=random.Random(20261205)
count=0

def cert_contains(box,rat):
    global count
    z=F(rat);count+=1
    if not F(box.lo,SCALE)<=z<=F(box.hi,SCALE):raise AssertionError((box,z))
for j in range(500):
    a=F(rng.randint(-60,60),rng.randint(1,70));b=F(rng.randint(-60,60),rng.randint(1,70))
    ca=B.fromfraction(a);cb=B.fromfraction(b)
    cert_contains(ca+cb,a+b);cert_contains(ca-cb,a-b);cert_contains(ca*cb,a*b)
    if b:cert_contains(cb.inv(),1/b);cert_contains(ca/cb,a/b)
for x in [F(i,37) for i in range(-120,121,7)]:
    if abs(x)>=4:continue
    si,co=sincos(B.fromfraction(x))
    mp.mp.dps=130
    m=mp.mpf(x.numerator)/x.denominator
    for b,t in [(si,mp.sin(m)),(co,mp.cos(m))]:
        count+=1
        l=mp.mpf(b.lo)/SCALE;h=mp.mpf(b.hi)/SCALE
        if not l<=t<=h:raise AssertionError('trigonometric interval miss')

# Independent exact algebra containment of composed rational expression,
# including all five mixed derivative coefficients and all s in a closed cell.
en.R=F(1,20);en.RBOX=B.segment(-en.R,en.R)
s,k,d=sp.symbols('s k d')
expr=(s+d)/(2+k*s+d)
for x in [F(19,20),F(1),F(21,20)]:
    S=en.H.var(en.TM.variable(F(1)),'s')
    K=en.H.var(F(1,5),'k')
    D=en.H.var(F(0),'d')
    Y=(S+D)/(2+K*S+D)
    for name,der in [('v',expr),('s',sp.diff(expr,s)),('k',sp.diff(expr,k)),('d',sp.diff(expr,d)),
                     ('sd',sp.diff(expr,s,d)),('kd',sp.diff(expr,k,d))]:
        val=sp.factor(der).subs({s:sp.Rational(x.numerator,x.denominator),k:sp.Rational(1,5),d:0})
        cert_contains(getattr(Y,name).rg(),F(int(sp.numer(val)),int(sp.denom(val))))

bad=0
for thunk in [lambda:B.segment(-1,1).inv(),lambda:en.TM.constant(B.segment(-1,1)).recip(),
              lambda:en.TM.variable(0).sc() if en.R>F(1,2) else en.TM.variable(0).sc()]:
    try:
        if bad==2:en.R=F(2,3);en.RBOX=B.segment(-en.R,en.R)
        thunk()
    except ArithmeticError:bad+=1
if bad!=3:raise AssertionError('must reject 3 negative injections')
print(json.dumps({'status':'PASS','containment_checks':count,'negative_fail_closed':bad,'optimized_safe_no_assert':True},indent=2))

"""Independent 16 vertex inertia proof of spectral gap on full s in [1/2,3].

The four candidate anchor locations and rational guard frequencies are
numerical input data. All inertia computations use the physical 16-node DtN
with integer-directed rational intervals, and all coverage inequalities exact.
"""
from fractions import Fraction as F
from independent_16vertex_interval import B,J,PAIRS
import json,hashlib
from pathlib import Path

ANCHORS=[('S',F(1,2),F('0.300'),F('0.576'),F('1.35')),
         ('E',F(1),F('0.196'),F('0.415'),F('1.49')),
         ('H',F(2),F('0.115'),F('0.245'),F('1.48')),
         ('J',F(3),F('0.082'),F('0.173'),F('1.48'))]

def inertia_at(s,k):
    # assembled directly from 16 physical vertices, not the 7-hub quotient
    if k<=0 or 2*k*max(F(1),s)>=2:raise ArithmeticError('pole-freeness unresolved')
    from independent_16vertex_interval import inertia
    return inertia(J.fixed(s),J.fixed(k))

def certify():
    rows=[]
    for name,s,u,v,r in ANCHORS:
        cu,cv=inertia_at(s,u),inertia_at(s,v)
        if (cu,cv)!=(2,2):raise ArithmeticError(('anchor count unexpected',name,cu,cv))
        if not 2*(r*u)**2<v**2:raise ArithmeticError(('cone spectral gap fails',name))
        rows.append(dict(anchor=name,s=str(s),u=str(u),v=str(v),r=str(r),inertias=[cu,cv],gap_margin_exact=str(v*v-2*(r*u)**2),
                         covered_s_interval=[str(s/r),str(s*r)]))
    # With a=1,b=c=s, point's distortion from anchor (1,q,q) is
    # max(1,s/q)/min(1,s/q), hence q/r<s<qr. Verify cover of closed target.
    intervals=sorted((a[1]/a[4],a[1]*a[4],a[0]) for a in ANCHORS)
    tip=F(1,2)
    for left,right,name in intervals:
        if left>tip:raise ArithmeticError(f'uncertified gap {tip} .. {left}')
        tip=max(tip,right)
    if tip<F(3):raise ArithmeticError('coverage ends too early')
    out={'status':'PASS','claim':'lambda2(s)>2 lambda1(s) for all s in closed [1/2,3]',
         'proof':'16 vertex rational inertia at 4 anchors + exact minmax cone distortion + overlapping exact open intervals',
         'anchors':rows,'cover_exceeds_3':str(tip)}
    target=Path(__file__).parent/'SPECTRAL_GAP_16VERTEX_CERTIFICATE.json'
    target.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':certify()

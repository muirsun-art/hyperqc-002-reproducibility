"""Independent exact first-mode identity check at the 26 submitted midpoints."""
from pathlib import Path
from fractions import Fraction as F
from math import factorial
import csv,json

ROOT=Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Run without -O: legacy checks in this audit program use Python asserts")
G=10**48

def box(l,h=None):
    h=l if h is None else h
    return F((l*G)//1,G), -F((-h*G)//1,G)

def plus(a,b):return a[0]+b[0],a[1]+b[1]

def neg(a):return -a[1],-a[0]

def mul(a,b):
    v=[x*y for x in a for y in b]
    return box(min(v),max(v))

def inverse(a):
    assert a[0]*a[1]>0
    return box(1/a[1],1/a[0])

def trig(x,odd):
    assert 0<x<2
    terms=[(-1)**j*x**(2*j+odd)/factorial(2*j+odd) for j in range(35)]
    # Alternating tail after initial terms decreases strictly for x<2.
    return box(sum(terms[:-1]),sum(terms))

def dtn_inertia(s,k,swap=False):
    assert k>0
    a=((1,2),(4,5))
    b=((2,3),(5,6))
    c=((3,4),(5,7))
    groups=(b,a,c) if swap else (b,c,a)
    W=[[box(F(0)) for _ in range(16)] for _ in range(16)]
    leaf=8
    for arms,matching in zip((F(1),s,s),groups):
        used={i for e in matching for i in e}
        edges=[(i,j,2*arms) for i,j in matching]
        for i in range(1,8):
            if i not in used:
                edges.append((i,leaf,arms))
                leaf+=1
        for i,j,L in edges:
            # Whole 16 by 16 symmetric matrix. No algebraic leaf reduction.
            i-=1;j-=1
            c2,s2=trig(k*L,0),trig(k*L,1)
            off=mul(box(k),inverse(s2))
            diag=mul(off,c2)
            W[i][i]=plus(W[i][i],diag)
            W[j][j]=plus(W[j][j],diag)
            W[i][j]=W[j][i]=neg(off)
    assert leaf==17
    pivots=[]
    for i in range(16):
        p=W[i][i]
        pivots.append(p)
        rp=inverse(p)
        for j in range(i+1,16):
            for l in range(j,16):
                W[l][j]=W[j][l]=plus(W[j][l],neg(mul(mul(W[j][i],W[i][l]),rp)))
    return sum(p[1]<0 for p in pivots),min(min(abs(p[0]),abs(p[1])) for p in pivots)

def main():
    root=ROOT.parent/"engines"/"direct02"
    cells=json.loads((root/"ROOT_POLYNOMIAL_CANDIDATES.json").read_text())["cells"]
    with (root/"FULL_DIAGONAL_Q_26_CELL_CERTIFICATE.csv").open() as f:rows=list(csv.DictReader(f))
    assert len(cells)==len(rows)==26
    margin=F(1)
    for j,(c,r) in enumerate(zip(cells,rows)):
        lo,hi,s,w=(F(c[key]) for key in ("lo","hi","center","radius"))
        assert s-w==lo and s+w==hi and w>0
        a=list(map(F,c["k_coefficient_decimals"]))
        eta=F(r["k_strip_radius_exact"])
        wmax=sum(abs(v)*w**i for i,v in enumerate(a) if i)+eta
        # Everywhere in parent band: positive k and below all Dirichlet poles;
        # also keeps the reduced Leaf DtN pivots positive.
        assert 0<a[0]-wmax and 2*max(F(1),hi)*(a[0]+wmax)<2
        count=[]
        for swapped in (False,True):
            for k in (a[0]-eta,a[0]+eta):
                n,m=dtn_inertia(s,k,swapped)
                count.append(n)
                margin=min(margin,m)
        assert count==[1,2,1,2],(j,count)
        print(j,str(s),count)
    print("26 full-band pole guards and 104 independent exact inertia counts passed.")
    print("Minimum pivot distance, floor at scale 1e20:",margin*10**20//1)
if __name__=="__main__":main()

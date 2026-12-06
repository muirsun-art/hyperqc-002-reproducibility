"""EXT14 interval certificates; Python 3.12 standard library only."""
from proof_checks import proof_require
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from dataclasses import dataclass

G=10**27

class Unresolved(ArithmeticError):
    """A certified precondition or nonzero margin was not established."""

def ceildiv(a,b):
    return -((-a)//b)

@dataclass(frozen=True)
class I:
    lo:int
    hi:int

    @staticmethod
    def from_bounds(a,b):
        a,b=F(a)*G,F(b)*G
        return I(a.numerator//a.denominator,ceildiv(b.numerator,b.denominator))

    @staticmethod
    def exact(x):
        return x if isinstance(x,I) else I.from_bounds(x,x)

    def __neg__(self):
        return I(-self.hi,-self.lo)

    def __add__(self,o):
        o=I.exact(o)
        return I(self.lo+o.lo,self.hi+o.hi)
    __radd__=__add__

    def __sub__(self,o):
        return self+-I.exact(o)

    def __mul__(self,o):
        o=I.exact(o)
        vals=(self.lo*o.lo,self.lo*o.hi,self.hi*o.lo,self.hi*o.hi)
        return I(min(vals)//G,ceildiv(max(vals),G))
    __rmul__=__mul__

    def inv(self):
        if self.lo<=0<=self.hi:
            raise Unresolved("interval denominator includes zero")
        return I(G*G//self.hi,ceildiv(G*G,self.lo))

    def __truediv__(self,o):
        return self*I.exact(o).inv()

    def signed(self):
        if self.lo>0:return 1
        if self.hi<0:return -1
        raise Unresolved("pivot sign unresolved")

    def outside(self, n=10**9):
        return self.lo*n//G,ceildiv(self.hi*n,G)

@lru_cache(maxsize=8192)
def sc(x):
    # Horner enclosure at the interval midpoint, then Lipschitz-1 extension.
    if max(abs(x.lo),abs(x.hi))>6*G:
        raise Unresolved("trigonometric argument exceeds supported range")
    m=(x.lo+x.hi)//2
    mid=I(m,m)
    z=mid*mid
    radius=max(m-x.lo,x.hi-m)
    polynomials=[]
    for parity in (1,0):
        n=27
        coeff=I.exact(F((-1)**n,factorial(2*n+parity)))
        for j in range(n-1,-1,-1):
            coeff=coeff*z+F((-1)**j,factorial(2*j+parity))
        if parity: coeff=mid*coeff
        # Lagrange bound on degree 41 for sin and 40 for cos.
        power=2*n+parity+1
        remainder=I.exact(F(6**power,factorial(power))).hi
        pad=radius+remainder
        polynomials.append(I(coeff.lo-pad,coeff.hi+pad))
    return tuple(polynomials)

@dataclass(frozen=True)
class AD:
    value:I
    dk:I
    dd:I

    @staticmethod
    def new(x,dk=0,dd=0):
        return x if isinstance(x,AD) else AD(I.exact(x),I.exact(dk),I.exact(dd))

    def __neg__(self):return AD(-self.value,-self.dk,-self.dd)

    def __add__(self,o):
        o=AD.new(o)
        return AD(self.value+o.value,self.dk+o.dk,self.dd+o.dd)
    __radd__=__add__

    def __sub__(self,o):return self+-AD.new(o)

    def __mul__(self,o):
        o=AD.new(o)
        return AD(self.value*o.value,self.dk*o.value+self.value*o.dk,
                  self.dd*o.value+self.value*o.dd)
    __rmul__=__mul__

    def inv(self):
        v=self.value.inv()
        return AD(v,-self.dk*v*v,-self.dd*v*v)

    def __truediv__(self,o):return self*AD.new(o).inv()

    def sc(self):
        s,c=sc(self.value)
        return AD(s,c*self.dk,c*self.dd),AD(c,-s*self.dk,-s*self.dd)

PAIRS=(((2,3),(5,6)),((3,4),(5,7)),((1,2),(4,5)))

def forms(p,k,root,amplitudes):
    """Reduced negative outgoing flux divided by k, eliminating leaves exactly."""
    xi=AD.new(0)
    adj={i:[] for i in range(1,8)}
    diag={i:AD.new(0) for i in adj}
    for length,pairs in zip(p,PAIRS):
        s,c=(k*length).sc()
        xi=xi+s/c
        for u,v in pairs:
            r,c2=(2*k*length).sc()
            if (2*k*length).value.hi>=3*G or r.value.lo<=0 or c.value.lo<=0:
                raise Unresolved("not below first edge/leaf pole")
            w=r.inv()
            diag[u]=diag[u]+w
            diag[v]=diag[v]+w
            adj[u].append((v,w))
            adj[v].append((u,w))
    pivots={}
    parent={}
    order=[]
    def eliminate(u,prev):
        order.append(u)
        v=diag[u]-xi
        for j,w in adj[u]:
            if j!=prev:
                child=eliminate(j,u)
                parent[j]=(u,w)
                v=v-w*w/child
        pivots[u]=v
        return v
    reduced=eliminate(root,0)
    if not amplitudes:
        return sum(v.value.signed()<0 for v in pivots.values())
    value={root:AD.new(1)}
    for j in order[1:]:
        u,w=parent[j]
        value[j]=value[u]*w/pivots[j]
    return reduced,value

def count(p,k,root=1):
    return forms(tuple(AD.new(l) for l in p),AD.new(k),root,False)

def moments(a,b,l,k):
    # Cauchy function a cos(kx)+b sin(kx); exact harmonic integrations.
    one=AD.new(1)
    c0=(a*a+b*b)/2
    cc=(a*a-b*b)/2
    cs=a*b
    s2,c2=(2*k*l).sc()
    s4,c4=(4*k*l).sc()
    C2,S2=s2/(2*k),(one-c2)/(2*k)
    C4,S4=s4/(4*k),(one-c4)/(4*k)
    N=l*c0+cc*C2+cs*S2
    V=l*(c0*c0+(cc*cc+cs*cs)/2)+2*c0*(cc*C2+cs*S2)+(cc*cc-cs*cs)*C4/2+cc*cs*S4
    return N,V

def shape_moment(s,d,k,root):
    p=(AD.new(1),AD.new(s-d,dd=-1),AD.new(s+d,dd=1))
    k=AD.new(k,dk=1)
    pivot,z=forms(p,k,root,True)
    n,v=AD.new(0),AD.new(0)
    for l,pairs in zip(p,PAIRS):
        used={u for pair in pairs for u in pair}
        for a,b in pairs:
            w=2*l
            si,co=(k*w).sc()
            x,y=moments(z[a],(z[b]-z[a]*co)/si,w,k)
            n,v=n+x,v+y
        for u in sorted(set(range(1,8))-used):
            _,co=(k*l).sc()
            x,y=moments(z[u]/co,AD.new(0),l,k)
            n,v=n+x,v+y
    if n.value.lo<=0:
        raise Unresolved("positive normalization not certified")
    M=v/(n*n)
    return M, pivot

@lru_cache(maxsize=8192)
def bracket(p):
    """Optional diagnostic: make a *certified* first-root bracket without legacy imports.

    The rational candidate endpoints come from the previously audited U0 cone
    anchor bounds; they are NOT accepted without exact inertia checks.
    Nothing in the principal 26/27-cell proof invokes this helper.
    """
    from EXT13_PRECONDITIONS import ANCHORS as CERTIFIED_ANCHORS
    p=tuple(F(x) for x in p)
    proof_require(len(p)==3 and all(x>0 for x in p), location="VERIFY_refined.py:bracket:shape")
    # A validated upper frequency for first positive eigenvalue at each anchor.
    # Both reflected cones have the same bound.
    for _,(q,upper,_,radius) in CERTIFIED_ANCHORS.items():
        for anchor in (q,(q[0],q[2],q[1])):
            ratios=tuple(x/y for x,y in zip(p,anchor))
            if max(ratios)>=radius*min(ratios):
                continue
            high=upper/min(ratios)
            low=high/8
            try:
                hi_count=count(p,high)
                for _ in range(12):
                    if count(p,low)==1:break
                    low/=2
                else:continue
                if hi_count!=2:continue
                for _ in range(28):
                    mid=(low+high)/2
                    if count(p,mid)==1:low=mid
                    elif count(p,mid)==2:high=mid
                    else:raise Unresolved("unexpected inertia in exploratory bracket")
                proof_require(count(p,low)==1 and count(p,high)==2,
                              location="VERIFY_refined.py:bracket:inertia")
                return low,high
            except (Unresolved,ZeroDivisionError):
                continue
    raise Unresolved("no cone-local, inertia-certified first-root bracket")

ANCHORS=(("1","1","1.49"),(".5",".5","1.35"),("2","2","1.48"),("3","3","1.48"),
         ("1","2","1.40"),(".5","1","1.37"),("1","3","1.37"),("1","5","1.35"))
ANCHORS=tuple((F(b),F(c),F(r)) for b,c,r in ANCHORS)
ANCHORS+=tuple((c,b,r) for b,c,r in ANCHORS if b!=c)

def cone_contains(sl,sh,dl,dh):
    for b,c,r in ANCHORS:
        for s in (sl,sh):
            for d in (dl,dh):
                t=(F(1),(s-d)/b,(s+d)/c)
                if min(t)<=0 or max(t)>=r*min(t):
                    break
            else:
                continue
            break
        else:
            return True
    return False

def enclosure(sl,sh,dl,dh):
    if not cone_contains(sl,sh,dl,dh):
        raise Unresolved("not in one certified cone")
    sm,dm=(sl+sh)/2,(dl+dh)/2
    center=(F(1),sm-dm,sm+dm)
    lo,hi=bracket(center)
    m=min(F(1),(sl-dh)/center[1],(sl+dl)/center[2])
    M=max(F(1),(sh-dl)/center[1],(sh+dh)/center[2])
    return I.from_bounds(lo/M,hi/m)

def certify(sl,sh,width):
    k=enclosure(sl,sh,-width,width)
    s,d=I.from_bounds(sl,sh),I.from_bounds(-width,width)
    reason=""
    for root in (1,6,7,5,2,3,4):
        try:
            moment,pivot=shape_moment(s,d,k,root)
            # The first frequency is even in d, so a divided difference can
            # use the same k on both sides, including off-shell intermediate points.
            slope=moment.dd
            if slope.lo>0:
                return slope,root,pivot.dk
            reason="derivative enclosure not positive"
        except Unresolved as e:
            reason=str(e)
    raise Unresolved(reason)

def certify_off_diagonal(s,d,r):
    sl,sh,dl,dh=s-r,s+r,d-r,d+r
    proof_require(dl>0, location="VERIFY_refined.py:259")
    k=enclosure(sl,sh,dl,dh)
    si=I.from_bounds(sl,sh)
    for root in (1,6,7,5,2,3,4):
        try:
            plus,_=shape_moment(si,I.from_bounds(dl,dh),k,root)
            minus,_=shape_moment(si,I.from_bounds(-dh,-dl),k,root)
            delta=plus.value-minus.value
            if delta.lo>0:
                q=delta/(I.from_bounds(dl,dh)*2)
                return q,root
        except Unresolved:
            continue
    raise Unresolved("direct sign bound inconclusive")

def main():
    import argparse, hashlib, subprocess, sys
    from pathlib import Path
    from zipfile import ZipFile
    parser=argparse.ArgumentParser()
    parser.add_argument("--base-zip",type=Path)
    parser.add_argument("--ext12-zip",type=Path)
    parser.add_argument("--ext13-zip",type=Path)
    args=parser.parse_args()
    checks=[
        (args.base_zip,"7d75c030a0fb2e50be5deca295412bd7a1069fdcb2d7d3b464714ce58b916f4a"),
        (args.ext12_zip,"ac17530b103b03dd3ee54c6c77c63d7fabd75764bed8c596a52b0e1363926720"),
        (args.ext13_zip,"9a5045c85b7ef8c73637260408494c43173290977719b0ca866d4ab93d48a96f"),
    ]
    for path,digest in checks:
        if path:
            proof_require(hashlib.sha256(path.read_bytes()).hexdigest()==digest, location="VERIFY_refined.py:290")
            print("Historical ZIP confirmed:",digest)
    if args.base_zip:
        with ZipFile(args.base_zip) as z:
            text=z.read("DERIVATION_RECORD.md").decode()
        code=text.split("~~~python\n",1)[1].split("\n~~~",1)[0]
        expected=text.split("~~~text\n",1)[1].split("\n~~~",1)[0]
        actual=subprocess.check_output([sys.executable,"-c",code],text=True)
        proof_require(actual.strip()==expected.strip(), location="VERIFY_refined.py:298")
        print("Original rational slope certificate matches:",actual.splitlines()[-1])
    # The small independent checker is shipped. Verify that the exact
    # geometric precondition used for every box can be rebuilt locally.
    checker=Path(__file__).with_name("EXT13_PRECONDITIONS.py")
    if args.ext13_zip:
        with ZipFile(args.ext13_zip) as z:
            proof_require(z.read("exact_cones.py")==checker.read_bytes(), location="VERIFY_refined.py:305")
    subprocess.run([sys.executable,str(checker)],check=True)
    print("All Q limits below are outward-rounded then multiplied by 1e9.")
    for s,w in [(F(".5"),F("0.0000001")),(F(".75"),F("0.0000001")),
                (F("1.5"),F("0.0000001")),(F("2"),F("0.00000007")),
                (F("3"),F("0.000000012"))]:
        q,u,pivot=certify(s-w,s+w,w)
        proof_require(q.outside()[0]>0, location="VERIFY_refined.py:312")
        print("Diagonal square, center / radius / bound / gauge:",s,w,q.outside(),u)
    # Continuous closed rectangle: 100 touching s-intervals, whole d-range
    # certified on EACH interval, not just tested at s-centres.
    left=F(".99999")
    step=F(".0000002")
    width=F(".0000001")
    bounds=[]
    for j in range(100):
        sl=left+j*step
        q,_,_=certify(sl,sl+step,width)
        bounds.append(q.outside())
    box=(min(l for l,h in bounds),max(h for l,h in bounds))
    proof_require(box[0]>0, location="VERIFY_refined.py:325")
    print("Equilateral rectangle:",left,left+100*step,-width,width,
          "Q bound",box,"closed tiles",len(bounds))
    for s,d in [(F("1.5"),F(".5")),(F("2"),F("1")),(F("3"),F("2"))]:
        r=F(".000001")
        q,u=certify_off_diagonal(s,d,r)
        proof_require(q.outside()[0]>0, location="VERIFY_refined.py:331")
        print("Off-diagonal mirrored pair center / radius / Q bound / gauge:",s,d,r,q.outside(),u)

if __name__=="__main__":
    main()

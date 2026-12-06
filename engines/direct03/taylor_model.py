"""Validated 1-D Taylor models, Q(s,0), Schur root and 2nd moment calculation.
All interval arithmetic uses integer outward rounding 10**27 via EXT14 certified methods.
This is a new exploratory implementation, not yet a proven full-interval result.
"""
from proof_checks import proof_require
from VERIFY_refined import I,F,sc,G,PAIRS,Unresolved
from dataclasses import dataclass
from math import factorial

N=8
R=F('0.01')
IX=None

def bound(i):
    return max(abs(i.lo),abs(i.hi))
def square_bound(i):
    return I(-bound(i),bound(i))
def abs_bound(i):
    return I(0,bound(i))

def init(n=8,r='0.01'):
    global N,R,IX
    N=n;R=F(r);IX=I.from_bounds(-R,R)

def iz():return I.exact(0)
def io():return I.exact(1)

@dataclass(frozen=True)
class T:
    a:tuple
    e:I
    @staticmethod
    def constant(v):
        if isinstance(v,T):return v
        if isinstance(v,I):x=v
        else:x=I.exact(v)
        return T((x,)+tuple(iz() for _ in range(N)),iz())
    @staticmethod
    def series(cs,err=0):
        proof_require(len(cs)<=N+1, location="taylor_model.py:39")
        return T(tuple(I.exact(c) for c in cs)+tuple(iz() for _ in range(N+1-len(cs))),I.exact(err))
    @staticmethod
    def variable(s0):return T.series([s0,1])
    def poly_range(self):
        z=self.a[-1]
        for k in range(N-1,-1,-1):z=z*IX+self.a[k]
        return z
    def rng(self):return self.poly_range()+self.e
    def __neg__(self):return T(tuple(-x for x in self.a),-self.e)
    def __add__(self,b):
        b=T.constant(b)
        return T(tuple(x+y for x,y in zip(self.a,b.a)),self.e+b.e)
    __radd__=__add__
    def __sub__(self,b):return self+(-T.constant(b))
    def __rsub__(self,b):return T.constant(b)+-self
    def __mul__(self,b):
        b=T.constant(b)
        cs=[iz() for _ in range(N+1)]
        tail=iz(); rpow=I.exact(R)
        # compute coefficients with outward rounding
        for j,a in enumerate(self.a):
            for k,bb in enumerate(b.a):
                term=a*bb
                if j+k<=N:cs[j+k]=cs[j+k]+term
                else:
                    # nonnegative absolute upper bound of x**(j+k)
                    tail=tail+abs_bound(term)*I.exact(R**(j+k))
        ea= self.e * b.poly_range() + b.e * self.poly_range() + self.e*b.e
        rem=ea+square_bound(tail)
        return T(tuple(cs),rem)
    __rmul__=__mul__
    def inv(self):
        f=self.rng()
        if f.lo<=0<=f.hi:raise Unresolved('TM denominator includes zero')
        b=[self.a[0].inv()]
        for j in range(1,N+1):
            z=iz()
            for i in range(1,j+1):z=z+self.a[i]*b[j-i]
            b.append(-b[0]*z)
        approx=T(tuple(b),iz())
        residual=T.constant(1)-self*approx
        re=residual.rng();mr=min(abs(f.lo),abs(f.hi))
        e=I.from_bounds(-F(bound(re),mr),F(bound(re),mr))
        return T(tuple(b),e)
    def __truediv__(self,b):return self*T.constant(b).inv()
    def __rtruediv__(self,b):return T.constant(b)*self.inv()
    def sc(self):
        a0=T.constant(self.a[0]); v=self-a0
        ran=v.rng(); eps=F(bound(ran),G)
        if eps>F(1,2):raise Unresolved('TM sin argument variation too large')
        s0,c0=sc(self.a[0])
        sinv=T.constant(0);cosv=T.constant(0)
        # sin series through degree 2N+1; max tail controlled by sin derivative.
        v2=v*v; po=T.constant(1)
        for j in range(N+1):
            cosv=cosv+po*F((-1)**j,factorial(2*j))
            sinv=sinv+po*v*F((-1)**j,factorial(2*j+1))
            po=po*v2
        rcos=eps**(2*N+2)/factorial(2*N+2)
        rsin=eps**(2*N+3)/factorial(2*N+3)
        cosv=T(cosv.a,cosv.e+I.from_bounds(-rcos,rcos))
        sinv=T(sinv.a,sinv.e+I.from_bounds(-rsin,rsin))
        return T.constant(s0)*cosv+T.constant(c0)*sinv, T.constant(c0)*cosv-T.constant(s0)*sinv

@dataclass(frozen=True)
class D:
    v:T
    d:T
    @staticmethod
    def const(v):
        if isinstance(v,D):return v
        return D(T.constant(v),T.constant(0))
    @staticmethod
    def var(v):return D(T.constant(v),T.constant(1))
    def __neg__(self):return D(-self.v,-self.d)
    def __add__(self,b):
        b=D.const(b);return D(self.v+b.v,self.d+b.d)
    __radd__=__add__
    def __sub__(self,b):return self+(-D.const(b))
    def __rsub__(self,b):return D.const(b)+-self
    def __mul__(self,b):
        b=D.const(b);return D(self.v*b.v,self.v*b.d+self.d*b.v)
    __rmul__=__mul__
    def inv(self):
        iv=self.v.inv()
        return D(iv,-self.d*iv*iv)
    def __truediv__(self,b):return self*D.const(b).inv()
    def __rtruediv__(self,b):return D.const(b)*self.inv()
    def sc(self):
        s,c=self.v.sc();return D(s,c*self.d),D(c,-s*self.d)


def graph(s,k,d=0):
    # s,k,d can be D or T or rationals; return first root Schur and N_d.
    s,k,d=D.const(s),D.const(k),D.const(d)
    p=(D.const(1),s-d,s+d)
    xi=D.const(0)
    adj={i:[] for i in range(1,8)}
    diag={i:D.const(0) for i in adj}
    for l,pairs in zip(p,PAIRS):
        si,co=(k*l).sc();xi=xi+si/co
        si2,_=(2*k*l).sc()
        if si2.v.rng().lo<=0 or co.v.rng().lo<=0:raise Unresolved('pole')
        w=1/si2
        for u,v in pairs:
            diag[u]=diag[u]+w;diag[v]=diag[v]+w
            adj[u].append((v,w));adj[v].append((u,w))
    pivot={};order=[];parent={}
    def rec(u,pr):
        order.append(u);z=diag[u]-xi
        for v,w in adj[u]:
            if v!=pr:
                z=z-w*w/rec(v,u)
                parent[v]=(u,w)
        pivot[u]=z;return z
    root=rec(1,0)
    z={1:D.const(1)}
    for v in order[1:]:
        u,w=parent[v]
        z[v]=z[u]*w/pivot[v]
    def moments(A,B,l):
        c0=(A*A+B*B)/2;cc=(A*A-B*B)/2;cs=A*B
        s2,c2=(2*k*l).sc();s4,c4=(4*k*l).sc()
        C2,S2=s2/(2*k),(1-c2)/(2*k)
        C4,S4=s4/(4*k),(1-c4)/(4*k)
        n=l*c0+cc*C2+cs*S2
        vv=l*(c0*c0+(cc*cc+cs*cs)/2)+2*c0*(cc*C2+cs*S2)+(cc*cc-cs*cs)*C4/2+cc*cs*S4
        return n,vv
    n,v=D.const(0),D.const(0)
    for l,pairs in zip(p,PAIRS):
        used={u for pair in pairs for u in pair}
        for a,b in pairs:
            leng=2*l;sn,co=(k*leng).sc()
            a2=(z[b]-z[a]*co)/sn
            nn,vv=moments(z[a],a2,leng)
            n,v=n+nn,v+vv
        for u in range(1,8):
            if u not in used:
                _,co=(k*l).sc()
                nn,vv=moments(z[u]/co,D.const(0),l)
                n,v=n+nn,v+vv
    m=v/(n*n)
    return root,m

if __name__=='__main__':
 init(n=7,r='0.0001')
 # The previous standalone demo imported an unused private helper
 # (diagonal_jet_refined) that is not part of the public proof. Removed.
 # benchmark at constant k from interval midpoint (no correlation)
 s=T.variable(F(1));k=T.constant('0.35')
 try:
  R_,M=graph(s,k,D.var(0)); print('root',R_.v.rng().outside(),'Q',M.d.rng().outside())
 except Exception as e:print(type(e).__name__,str(e))

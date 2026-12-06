"""Rigorous selected mixed derivatives (s,d) and (k,d) over Taylor models."""
from dataclasses import dataclass
from typing import Any
import taylor_model as tm
from VERIFY_refined import PAIRS,Unresolved
T=tm.T

def ZZ():return T.constant(0)
def OO():return T.constant(1)

@dataclass(frozen=True)
class J:
    v:T
    s:T
    k:T
    d:T
    sd:T
    kd:T
    @staticmethod
    def const(v):
        if isinstance(v,J):return v
        return J(T.constant(v),ZZ(),ZZ(),ZZ(),ZZ(),ZZ())
    @staticmethod
    def var(v,direction):
        w=J.const(v)
        vals={"s":(OO(),ZZ(),ZZ()),"k":(ZZ(),OO(),ZZ()),"d":(ZZ(),ZZ(),OO())}
        a,b,c=vals[direction]
        return J(w.v,a,b,c,ZZ(),ZZ())
    def __neg__(self):return J(-self.v,-self.s,-self.k,-self.d,-self.sd,-self.kd)
    def __add__(self,b):
        b=J.const(b);return J(self.v+b.v,self.s+b.s,self.k+b.k,self.d+b.d,self.sd+b.sd,self.kd+b.kd)
    __radd__=__add__
    def __sub__(self,b):return self+-J.const(b)
    def __rsub__(self,b):return J.const(b)+-self
    def __mul__(self,b):
        b=J.const(b)
        return J(self.v*b.v,
                 self.s*b.v+self.v*b.s,self.k*b.v+self.v*b.k,self.d*b.v+self.v*b.d,
                 self.sd*b.v+self.s*b.d+self.d*b.s+self.v*b.sd,
                 self.kd*b.v+self.k*b.d+self.d*b.k+self.v*b.kd)
    __rmul__=__mul__
    def inv(self):
        z=self.v.inv();z2=z*z
        d=-z2*self.d
        return J(z,-z2*self.s,-z2*self.k,d,
                 2*z2*z*self.s*self.d-z2*self.sd,
                 2*z2*z*self.k*self.d-z2*self.kd)
    def __truediv__(self,b):return self*J.const(b).inv()
    def __rtruediv__(self,b):return J.const(b)*self.inv()
    def sc(self):
        sn,co=self.v.sc()
        return (J(sn,co*self.s,co*self.k,co*self.d,
                  co*self.sd-sn*self.s*self.d,
                  co*self.kd-sn*self.k*self.d),
                J(co,-sn*self.s,-sn*self.k,-sn*self.d,
                  -sn*self.sd-co*self.s*self.d,
                  -sn*self.kd-co*self.k*self.d))

def system(s,k,d):
    p=(J.const(1),s-d,s+d)
    xi=J.const(0)
    adj={i:[] for i in range(1,8)}
    diag={i:J.const(0) for i in adj}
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
        order.append(u); z=diag[u]-xi
        for v,w in adj[u]:
            if v!=pr:
                z=z-w*w/rec(v,u)
                parent[v]=(u,w)
        pivot[u]=z;return z
    root=rec(1,0)
    z={1:J.const(1)}
    for v in order[1:]:
        u,w=parent[v];z[v]=z[u]*w/pivot[v]
    def moments(A,B,l):
        c0=(A*A+B*B)/2;cc=(A*A-B*B)/2;cs=A*B
        s2,c2=(2*k*l).sc();s4,c4=(4*k*l).sc()
        C2,S2=s2/(2*k),(1-c2)/(2*k)
        C4,S4=s4/(4*k),(1-c4)/(4*k)
        n=l*c0+cc*C2+cs*S2
        vv=l*(c0*c0+(cc*cc+cs*cs)/2)+2*c0*(cc*C2+cs*S2)+(cc*cc-cs*cs)*C4/2+cc*cs*S4
        return n,vv
    n,v=J.const(0),J.const(0)
    for l,pairs in zip(p,PAIRS):
        used={u for pair in pairs for u in pair}
        for a,b in pairs:
            leng=2*l;sn,co=(k*leng).sc()
            B=(z[b]-z[a]*co)/sn
            nn,vv=moments(z[a],B,leng)
            n=n+nn;v=v+vv
        for u in range(1,8):
            if u not in used:
                _,co=(k*l).sc()
                nn,vv=moments(z[u]/co,J.const(0),l)
                n=n+nn;v=v+vv
    M=v/(n*n)
    return root,M

def calc(s,k):
    S=J.var(s,'s');K=J.var(k,'k');D=J.var(0,'d')
    R,M=system(S,K,D)
    q=M.d
    qp=M.sd-M.kd*R.s/R.k
    return q,qp,R

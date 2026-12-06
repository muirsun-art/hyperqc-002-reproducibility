"""Independent 16-vertex physical-graph rational Taylor proof attempt.

Does not import the first proof implementation. Reuses ONLY untrusted candidate
frequency polynomials and the BSS physical-edge pairing data from the paper.
Uses a separate 10**50 integer outward interval ring (from local second
engine) and independently written polynomial-error Taylor algebra, with
physical 16-node leaf elimination rather than 7-node reduction.

A PASS must include explicit per-cell verification of the strip, root identity,
Q positive and Qprime negative. On any exception emit UNRESOLVED.
"""
import os,json,time,csv,math,hashlib
from fractions import Fraction as F
from dataclasses import dataclass
from pathlib import Path
from independent_16vertex_interval import B, SCALE, sincos

N=8
ZERO=B.fromfraction(0);ONE=B.fromfraction(1)
def iabs(x):return max(abs(x.lo),abs(x.hi))
def sym_abs(x):v=iabs(x);return B(-v,v)
def bmul(x,y):return x*y

def _fpow(r,n):return B.fromfraction(r**n)

@dataclass(frozen=True)
class TM:
    cs:tuple
    er:B
    @classmethod
    def constant(cls,v):
        if isinstance(v,TM):return v
        return cls((B.fromfraction(v),)+(ZERO,)*N,ZERO)
    @classmethod
    def coeff(cls,raw):
        if len(raw)>N+1:raise ValueError('Taylor order')
        return cls(tuple(B.fromfraction(x) for x in raw)+(ZERO,)*(N+1-len(raw)),ZERO)
    @classmethod
    def interval(cls,v):
        return cls((B.fromfraction(v),)+(ZERO,)*N,ZERO)
    @classmethod
    def variable(cls,v):return cls.coeff((v,1))
    def rg_poly(self):
        x=self.cs[N]
        for v in self.cs[N-1::-1]:x=x*RBOX+v
        return x
    def rg(self):return self.rg_poly()+self.er
    def __neg__(self):return TM(tuple(-x for x in self.cs),-self.er)
    def __add__(self,y):
        y=tm(y)
        return TM(tuple(a+b for a,b in zip(self.cs,y.cs)),self.er+y.er)
    __radd__=__add__
    def __sub__(self,y):return self+-tm(y)
    def __rsub__(self,y):return tm(y)+-self
    def __mul__(self,y):
        y=tm(y)
        arr=[ZERO for _ in range(N+1)];err=ZERO
        for i,a in enumerate(self.cs):
            for j,b in enumerate(y.cs):
                if i+j<=N:arr[i+j]=arr[i+j]+a*b
                else:err=err+sym_abs(a*b)*_fpow(R,i+j)
        remainder=self.er*y.rg_poly()+y.er*self.rg_poly()+self.er*y.er+err
        return TM(tuple(arr),remainder)
    __rmul__=__mul__
    def recip(self):
        enclosure=self.rg()
        if enclosure.lo<=0<=enclosure.hi:raise ArithmeticError('TM reciprocal denominator includes 0')
        coeff=[self.cs[0].inv()]
        for k in range(1,N+1):
            acc=ZERO
            for j in range(1,k+1):acc=acc+self.cs[j]*coeff[k-j]
            coeff.append(-(acc*coeff[0]))
        guess=TM(tuple(coeff),ZERO)
        residual=(TM.constant(1)-self*guess).rg()
        dist=min(abs(enclosure.lo),abs(enclosure.hi))
        # true |1/f - guess| <= max|1-f*guess|/min|f|
        rad=(iabs(residual)*SCALE+dist-1)//dist
        return TM(tuple(coeff),B(-rad,rad))
    def __truediv__(self,y):return self*tm(y).recip()
    def __rtruediv__(self,y):return tm(y)*self.recip()
    def sc(self):
        const=TM.constant(self.cs[0]); deviation=self-const
        devrange=deviation.rg();e=iabs(devrange)
        if e>SCALE//2:raise ArithmeticError('TM trig perturbation >1/2')
        sa,ca=sincos(self.cs[0]);s=TM.constant(0);c=TM.constant(0)
        # A finite exact polynomial in the perturbation; Lagrange tails bounded by e^j/j!
        poweven=TM.constant(1);sq=deviation*deviation
        for j in range(N+1):
            c=c+ poweven * F((-1)**j,math.factorial(2*j))
            s=s+ poweven*deviation * F((-1)**j,math.factorial(2*j+1))
            poweven=poweven*sq
        efrac=F(e,SCALE)
        es=B.fromfraction(efrac**(2*N+3)/math.factorial(2*N+3))
        ec=B.fromfraction(efrac**(2*N+2)/math.factorial(2*N+2))
        s=TM(s.cs,s.er+sym_abs(es));c=TM(c.cs,c.er+sym_abs(ec))
        return TM.interval(sa)*c+TM.interval(ca)*s, TM.interval(ca)*c-TM.interval(sa)*s

def tm(x):return x if isinstance(x,TM) else TM.constant(x)

# Mixed derivatives d/ds,d/dk,d/dd, plus their sd and kd cross terms.
# This is a six-component hyperdual ring (different from previous 8-bit J).
@dataclass(frozen=True)
class H:
    v:TM;s:TM;k:TM;d:TM;sd:TM;kd:TM
    @classmethod
    def const(cls,x):
        if isinstance(x,H):return x
        return cls(tm(x),TM.constant(0),TM.constant(0),TM.constant(0),TM.constant(0),TM.constant(0))
    @classmethod
    def var(cls,x,kind):
        v=cls.const(x);on=TM.constant(1)
        p=dict(v=v.v,s=v.s,k=v.k,d=v.d,sd=v.sd,kd=v.kd);p[kind]=on;return cls(**p)
    def __add__(self,o):
        o=h(o);return H(*(x+y for x,y in zip(self.__dict__.values(),o.__dict__.values())))
    __radd__=__add__
    def __neg__(self):return H(*(-x for x in self.__dict__.values()))
    def __sub__(self,o):return self+-h(o)
    def __rsub__(self,o):return h(o)+-self
    def __mul__(self,o):
        o=h(o);v,s,k,d,sd,kd=self.v,self.s,self.k,self.d,self.sd,self.kd
        w,a,b,c,ac,bc=o.v,o.s,o.k,o.d,o.sd,o.kd
        return H(v*w,s*w+v*a,k*w+v*b,d*w+v*c,sd*w+s*c+d*a+v*ac,kd*w+k*c+d*b+v*bc)
    __rmul__=__mul__
    def recip(self):
        inv=self.v.recip();inv2=inv*inv;inv3=inv2*inv
        return H(inv,-inv2*self.s,-inv2*self.k,-inv2*self.d,
                 2*inv3*self.s*self.d-inv2*self.sd,
                 2*inv3*self.k*self.d-inv2*self.kd)
    def __truediv__(self,o):return self*h(o).recip()
    def __rtruediv__(self,o):return h(o)*self.recip()
    def sc(self):
        sa,ca=self.v.sc();s,k,d,sd,kd=self.s,self.k,self.d,self.sd,self.kd
        return (H(sa,ca*s,ca*k,ca*d,ca*sd-sa*s*d,ca*kd-sa*k*d),
                H(ca,-sa*s,-sa*k,-sa*d,-sa*sd-ca*s*d,-sa*kd-ca*k*d))
def h(x):return H.const(x)

# Independent 16-node construction: paired hubs and nine distinct Neumann leaves.
PHYSICAL_PAIRS=[((2,3),(5,6)),((3,4),(5,7)),((1,2),(4,5))]
def phys_edges(s,d):
    sizes=(h(1),s-d,s+d);out=[];leaf=7
    for length,pairs in zip(sizes,PHYSICAL_PAIRS):
        covered=set()
        for a,b in pairs:
            covered|={a,b};out.append((a-1,b-1,2*length))
        for hub in range(1,8):
            if hub not in covered:out.append((hub-1,leaf,length));leaf+=1
    if len(out)!=15 or leaf!=16:raise AssertionError('bad physical graph')
    return out

def physical_tree(s,k,d):
    edges=phys_edges(s,d)
    diag=[h(0) for _ in range(16)];adj=[[] for _ in range(16)]
    for a,b,L in edges:
        sn,co=(k*L).sc();sc=sn.v.rg()
        if sc.lo<=0:raise ArithmeticError('physical DtN sin pole guard')
        cot=co/sn;cross=-(1/sn)
        diag[a]=diag[a]+cot;diag[b]=diag[b]+cot
        adj[a].append((b,cross));adj[b].append((a,cross))
    parent=[-1]*16;coeff=[h(0) for _ in range(16)];piv=[None]*16;order=[]
    def walk(node,prev):
        z=diag[node];order.append(node)
        for v,w in adj[node]:
            if v!=prev:
                p=walk(v,node)
                z=z-w*w/p;parent[v]=node;coeff[v]=-w
        piv[node]=z;return z
    residual=walk(0,-1)
    if len(order)!=16:raise ArithmeticError('not a tree')
    values=[h(0) for _ in range(16)];values[0]=h(1)
    for node in order[1:]:values[node]=values[parent[node]]*coeff[node]/piv[node]
    return edges,residual,values

def physical_moments(edges,k,v):
    mass=h(0);fourth=h(0)
    for a,b,length in edges:
        sn,co=(k*length).sc()
        amp=v[a];w=(v[b]-amp*co)/sn
        c0=(amp*amp+w*w)/2;cc=(amp*amp-w*w)/2;cs=amp*w
        s2,c2=(2*k*length).sc();s4,c4=(4*k*length).sc()
        i2=s2/(2*k);j2=(1-c2)/(2*k)
        i4=s4/(4*k);j4=(1-c4)/(4*k)
        mass=mass+length*c0+cc*i2+cs*j2
        fourth=fourth+length*(c0*c0+(cc*cc+cs*cs)/2)+2*c0*(cc*i2+cs*j2)+(cc*cc-cs*cs)*i4/2+cc*cs*j4
    return mass,fourth

def graph(s,k,moments=True):
    s=h(s);k=h(k);d=H.var(TM.constant(0),'d') if moments else h(0)
    edges,R,v=physical_tree(s,k,d)
    if not moments:return R,None
    n,vv=physical_moments(edges,k,v)
    if n.v.rg().lo<=0:raise ArithmeticError('L2 mass not positive')
    return R,vv/(n*n)

def run_cell(cid,cell,verbose=True):
    tic=time.time()
    global R,RBOX
    lo,hi,center,r=map(F,(cell['lo'],cell['hi'],cell['center'],cell['radius']))
    if (lo+hi)/2!=center or (hi-lo)/2!=r:raise ValueError('bad cell geometry')
    R=r;RBOX=B.segment(-r,r)
    sval=H.var(TM.variable(center),'s')
    khat=TM.coeff(tuple(F(x) for x in cell['k_coefficient_decimals']))
    residual,_=graph(sval,H.var(khat,"k"),moments=False)
    rho=F(iabs(residual.v.rg()),SCALE)
    dr=residual.k.rg();dr_sign=dr.sign();m0=F(min(abs(dr.lo),abs(dr.hi)),SCALE)
    eta=3*rho/m0
    # construct exact [-eta,+eta] independently of 10**50 lattice rounding
    kband=TM(khat.cs,B.segment(-eta,eta))
    Rstrip,M=graph(sval,H.var(kband,'k'),moments=True)
    derivative=Rstrip.k.rg();sign=derivative.sign();strength=F(min(abs(derivative.lo),abs(derivative.hi)),SCALE)
    if sign!=dr_sign or strength*eta<=rho:raise ArithmeticError('root strip lacks uniform existence/uniqueness')
    q=M.d.rg(); qp=(M.sd-M.kd*Rstrip.s/Rstrip.k).rg()
    # Candidate center root bracketing is verified using original *second* engine with
    # 16 physical nodes, but not our Taylor engine, at rational frequency endpoints.
    # Count at the cell's center with exact 16-node interval LDL.
    from independent_16vertex_interval import inertia,J
    kl=F(khat.cs[0].lo,SCALE)-eta;kr=F(khat.cs[0].hi,SCALE)+eta
    if kl<=0:raise ArithmeticError('non-positive root band')
    cnt=(inertia(J.fixed(center),J.fixed(B.fromfraction(kl))),inertia(J.fixed(center),J.fixed(B.fromfraction(kr))))
    if cnt!=(1,2):raise ArithmeticError(f'wrong spectral identity counts {cnt}')
    print('DEBUG Q=',float(F(q.lo,SCALE)),float(F(q.hi,SCALE)),'QP=',float(F(qp.lo,SCALE)),float(F(qp.hi,SCALE)),'eta=',float(eta),flush=True)
    if q.lo<=int(F('0.0003174')*SCALE) or qp.hi>=int(-F('0.0003')*SCALE):raise ArithmeticError('target signs not certified')
    return {'cell':cid,'lo':str(lo),'hi':str(hi),'k_strip_radius':str(eta),'count_left':cnt[0],'count_right':cnt[1],
           'q_lower_num':str(q.lo),'qprime_upper_num':str(qp.hi),'denominator':str(SCALE),'status':'PASS','seconds':round(time.time()-tic,2)}

R=F(1,100);RBOX=B.segment(-R,R)
if __name__=='__main__':
    cs=json.loads((Path(__file__).parent/'UNTRUSTED_ROOT_CANDIDATES.json').read_text())['cells']
    want=[int(s) for s in os.environ.get('CELLS','0').split(',')]
    output=[]
    for id in want:
        print('RUNNING',id,flush=True)
        try:
            rec=run_cell(id,cs[id]);print('PASS',json.dumps(rec),flush=True)
        except Exception as e:
            rec={'cell':id,'status':'UNRESOLVED','error':repr(e)};print('UNRESOLVED',repr(e),flush=True)
        output.append(rec)
    (Path(__file__).parent/'FULL16_ATTEMPT.json').write_text(json.dumps(output,ensure_ascii=False,indent=2)+'\n')

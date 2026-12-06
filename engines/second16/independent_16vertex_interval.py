"""Second-engine rational interval spot certification, 16-vertex *physical* BSS graph.

Does NOT import any project verifier; intervals round outward at 10**50.
2nd-order mixed automatic differentiation uses square-free monomials in s,k,d.
The sampled small CLOSED s ranges, not the whole [1/2,3], are claimed.
Candidate k approximations are NOT proof inputs: both bracket signs and DtN inertia
are certified in the present script with exact rational interval arithmetic.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import csv, json, hashlib, sys, time

SCALE=10**50

def ceil(n,d): return -((-n)//d)

@dataclass(frozen=True)
class B:
 lo:int
 hi:int
 @staticmethod
 def fromfraction(v):
  if isinstance(v,B): return v
  t=F(v)*SCALE
  return B(t.numerator//t.denominator,ceil(t.numerator,t.denominator))
 @staticmethod
 def segment(lo,hi):
  a,b=B.fromfraction(lo),B.fromfraction(hi)
  return B(a.lo,b.hi)
 @staticmethod
 def fromraw(lo,hi):return B(lo,hi)
 def __add__(self,b):
  b=B.fromfraction(b); return B(self.lo+b.lo,self.hi+b.hi)
 __radd__=__add__
 def __neg__(self):return B(-self.hi,-self.lo)
 def __sub__(self,b):return self+-B.fromfraction(b)
 def __rsub__(self,b):return B.fromfraction(b)+-self
 def __mul__(self,b):
  b=B.fromfraction(b); v=[x*y for x in (self.lo,self.hi) for y in (b.lo,b.hi)]
  return B(min(v)//SCALE,ceil(max(v),SCALE))
 __rmul__=__mul__
 def inv(self):
  if self.lo<=0<=self.hi:raise ArithmeticError('interval division across zero')
  return B((SCALE*SCALE)//self.hi,ceil(SCALE*SCALE,self.lo))
 def __truediv__(self,b):return self*B.fromfraction(b).inv()
 def __rtruediv__(self,b):return B.fromfraction(b)*self.inv()
 def contains_zero(self):return self.lo<=0<=self.hi
 def sign(self):
  if self.lo>0:return 1
  if self.hi<0:return -1
  raise ArithmeticError(f'undetermined sign {self}')
 def tostr(self):return f'[{F(self.lo,SCALE)},{F(self.hi,SCALE)}]'
 def decimals(self):return f'[{float(F(self.lo,SCALE)):.15g},{float(F(self.hi,SCALE)):.15g}]'

# Rigorously bound sin, cos at every x in an interval, via rational Horner at
# the rational midpoint, Taylor-Lagrange remainder, and Lipschitz constant 1.
# No floating point operation participates in any certification.
COEFF_S=[F((-1)**i,factorial(2*i+1)) for i in range(34)]
COEFF_C=[F((-1)**i,factorial(2*i)) for i in range(34)]

def sincos(x):
 x=B.fromfraction(x)
 if max(abs(x.lo),abs(x.hi))>4*SCALE:raise ArithmeticError('trig outside proven |x|<=4')
 mid=(x.lo+x.hi)//2
 radius=max(x.hi-mid,mid-x.lo)
 y=B(mid,mid); yy=y*y
 sinp=B.fromfraction(COEFF_S[-1]);cosp=B.fromfraction(COEFF_C[-1])
 for i in range(32,-1,-1):
  sinp=sinp*yy+COEFF_S[i]
  cosp=cosp*yy+COEFF_C[i]
 sinp=sinp*y
 # Lagrange form error bounds |x|**(2*n+2)/(2*n+2)! for sin,
 # |x|**(2*n+1)/(2*n+1)! for cos: bound both conservatively.
 es=B.fromfraction(F(4**68,factorial(68)))
 ec=B.fromfraction(F(4**67,factorial(67)))
 ps=radius+es.hi;pc=radius+ec.hi
 return B(sinp.lo-ps,sinp.hi+ps),B(cosp.lo-pc,cosp.hi+pc)

MON=(0,1,2,4,3,5,6,7) # subset-bit masks: s=1,k=2,d=4; all 8
@dataclass(frozen=True)
class J:
 v:tuple
 @staticmethod
 def fixed(x):return J((B.fromfraction(x),)+(B.fromfraction(0),)*7)
 @staticmethod
 def var(x,bit):
  v=list(J.fixed(x).v);v[bit]=B.fromfraction(1);return J(tuple(v))
 def __add__(self,b):
  b=jj(b);return J(tuple(x+y for x,y in zip(self.v,b.v)))
 __radd__=__add__
 def __neg__(self):return J(tuple(-x for x in self.v))
 def __sub__(self,b):return self+-jj(b)
 def __rsub__(self,b):return jj(b)+-self
 def __mul__(self,b):
  b=jj(b);out=[B.fromfraction(0) for _ in range(8)]
  for i in range(8):
   if all(v==0 for v in (self.v[i].lo,self.v[i].hi)):continue
   for k in range(8):
    if i&k==0: out[i|k]=out[i|k]+self.v[i]*b.v[k]
  return J(tuple(out))
 __rmul__=__mul__
 def inverse(self):
  one=J.fixed(self.v[0].inv())
  d=J((B.fromfraction(0),)+self.v[1:])
  t=d*one
  return one*(J.fixed(1)-t+t*t-t*t*t)
 def __truediv__(self,b):return self*jj(b).inverse()
 def __rtruediv__(self,b):return jj(b)*self.inverse()
 def sc(self):
  s,c=sincos(self.v[0]);delta=J((B.fromfraction(0),)+self.v[1:]);delta2=delta*delta
  delta3=delta2*delta
  cs=J.fixed(1)-delta2/2
  ss=delta-delta3/6
  return J.fixed(s)*cs+J.fixed(c)*ss,J.fixed(c)*cs-J.fixed(s)*ss

def jj(x):return x if isinstance(x,J) else J.fixed(x)

# Build 16 vertices literally: pair physical edges of length 2l and separate
# pendant physical edges of length l. This is NOT the 7-star Schur graph code.
# Pairs are re-entered from the paper's Table 1, not imported from verifier.
PAIRS=[((2,3),(5,6)),((3,4),(5,7)),((1,2),(4,5))]

def physical_edges(s,d):
 sizes=[jj(1),jj(s)-jj(d),jj(s)+jj(d)]
 result=[]; leaf=8
 for L,matching in zip(sizes,PAIRS):
  covered={v for edge in matching for v in edge}
  for i,j in matching:result.append((i-1,j-1,L*2))
  for i in range(1,8):
   if i not in covered:
    result.append((i-1,leaf-1,L));leaf+=1
  
 if leaf!=17 or len(result)!=15:raise RuntimeError('physical tree assembly error')
 return result

def matrix(edges,k):
 zero=jj(0); mat=[[zero for _ in range(16)] for _ in range(16)]
 for i,j,l in edges:
  sn,co=(k*l).sc()
  if sn.v[0].sign()!=1:raise ArithmeticError('sin pole bound not positive')
  cot=co/sn; off=-(1/sn)
  mat[i][i]=mat[i][i]+cot;mat[j][j]=mat[j][j]+cot
  mat[i][j]=mat[i][j]+off;mat[j][i]=mat[j][i]+off
 return mat

def solve_with_fixed_hub(mat):
 # Enforce rows 2..16, fix z_1=1, then evaluate row1 flux residual.
 m=[[mat[i][j] for j in range(1,16)] for i in range(1,16)]
 rhs=[-mat[i][0] for i in range(1,16)]
 for i in range(15):
  pivot=m[i][i]
  pivot.v[0].sign()
  for r in range(i+1,15):
   t=m[r][i]/pivot
   rhs[r]=rhs[r]-t*rhs[i]
   for c in range(i+1,15):m[r][c]=m[r][c]-t*m[i][c]
   m[r][i]=jj(0)
 z=[jj(0) for _ in range(15)]
 for i in range(14,-1,-1):
  a=rhs[i]
  for j in range(i+1,15):a=a-m[i][j]*z[j]
  z[i]=a/m[i][i]
 full=[jj(1)]+z
 r=sum((mat[0][j]*full[j] for j in range(16)),jj(0))
 return full,r

def inertia(s,k):
 # Finite-dimensional Gaussian/LDL inertia on 16 vertices; all pivots sign definite.
 m=matrix(physical_edges(s,jj(0)),jj(k))
 neg=0
 for i in range(16):
  p=m[i][i].v[0];neg+=p.sign()<0
  inv=p.inv()
  for j in range(i+1,16):
   for t in range(j,16):
    m[j][t]=m[j][t]-m[j][i]*jj(inv)*m[i][t]
    m[t][j]=m[j][t]
 return neg

def moments(edges,k,z):
 nn=jj(0);vv=jj(0)
 for i,j,l in edges:
  sn,co=(k*l).sc()
  A=z[i];B=(z[j]-A*co)/sn
  a0=(A*A+B*B)/2;ac=(A*A-B*B)/2;az=A*B
  s2,c2=(2*k*l).sc(); s4,c4=(4*k*l).sc()
  cs2=s2/(2*k);ss2=(1-c2)/(2*k)
  cs4=s4/(4*k);ss4=(1-c4)/(4*k)
  nn=nn+l*a0+ac*cs2+az*ss2
  vv=vv+l*(a0*a0+(ac*ac+az*az)/2)+2*a0*(ac*cs2+az*ss2)+(ac*ac-az*az)*cs4/2+ac*az*ss4
 return nn,vv

def evaluate(srange,krange,derivative=True):
 s=J.var(srange,1) if derivative else J.fixed(srange)
 d=J.var(0,4) if derivative else J.fixed(0)
 k=J.var(krange,2) if derivative else J.fixed(krange)
 edges=physical_edges(s,d)
 A=matrix(edges,k)
 z,r=solve_with_fixed_hub(A)
 if not derivative:return r
 n,v=moments(edges,k,z)
 if n.v[0].sign()!=1:raise ArithmeticError('Norm interval not positive')
 q=v/(n*n)
 qval=q.v[4]
 qs=q.v[5]
 qk=q.v[6]
 # residual derivative r_s and r_k using our general subset-bit ring
 if r.v[2].contains_zero():raise ArithmeticError('R_k contains 0')
 qprime=qs-qk*r.v[1]/r.v[2]
 return {'Q':qval,'Qprime':qprime,'Rk':r.v[2],'Rs':r.v[1],'norm':n.v[0]}

def find_nominal_root(s):
 # mpmath ONLY chooses a candidate centre, never used for any claimed proof.
 import mpmath as mp
 mp.mp.dps=70
 from scipy.optimize import brentq
 import numpy as np
 def residual_float(k):
  ss=[1,float(s),float(s)]
  A=np.zeros((16,16));leaf=8
  for l,pairs in zip(ss,PAIRS):
   covered={v for i,j in pairs for v in (i,j)}
   ed=[(i-1,j-1,2*l) for i,j in pairs]
   for i in range(1,8):
    if i not in covered: ed.append((i-1,leaf-1,l));leaf+=1
   for i,j,l2 in ed:
    off=1/np.sin(k*l2)
    A[i,i]+=np.cos(k*l2)*off;A[j,j]+=np.cos(k*l2)*off
    A[i,j]-=off;A[j,i]-=off
  return A[0,0]-A[0,1:]@np.linalg.solve(A[1:,1:],A[1:,0])
 # first positive eigenfrequency in numerical survey with bracketing
 ks=np.linspace(0.01,0.6,150)
 candidates=[]
 for l,r in zip(ks[:-1],ks[1:]):
  if residual_float(l)*residual_float(r)<0:
   z=brentq(residual_float,l,r,xtol=1e-15)
   try:
    if inertia(J.fixed(s),J.fixed(F(str(z-1e-10))))==1 and inertia(J.fixed(s),J.fixed(F(str(z+1e-10))))==2:
     candidates.append(z)
   except Exception:pass
 if not candidates:raise RuntimeError('could not locate numerical first root')
 z=candidates[0]
 def mp_res(k):
  M=mp.matrix(16); leaf=8
  for l,pairs in zip([mp.mpf(1),mp.mpf(str(s)),mp.mpf(str(s))],PAIRS):
   covered={v for a,b in pairs for v in (a,b)}
   ed=[(i-1,j-1,2*l) for i,j in pairs]
   for i in range(1,8):
    if i not in covered:ed.append((i-1,leaf-1,l));leaf+=1
   for a,b,L in ed:
    sn=mp.sin(k*L);cc=mp.cos(k*L)/sn; oo=-1/sn
    M[a,a]+=cc;M[b,b]+=cc;M[a,b]+=oo;M[b,a]+=oo
  sol=mp.lu_solve(M[1:16,1:16],-M[1:16,0])
  return M[0,0]+sum(M[0,j]*sol[j-1] for j in range(1,16))
 root=mp.findroot(mp_res,(mp.mpf(str(z-1e-8)),mp.mpf(str(z+1e-8))))
 return F(mp.nstr(root,55))

def certify(center,halfwidth=F('1e-20'),krad=F('1e-17')):
 start=time.time()
 k0=find_nominal_root(center)
 sl,sh=center-halfwidth,center+halfwidth
 lo,hi=k0-krad,k0+krad
 # Rational guard: every physical-edge angle is strictly between 0 and 3 < pi.
 # Thus all edge Dirichlet poles are excluded and DtN inertia counts the spectrum.
 max_l=2*max(F(1),sh)
 if not (lo>0 and max_l*hi<3):raise ArithmeticError('Dirichlet-pole guard failed')
 sr=B.segment(sl,sh)
 # Unambiguous root in every (s fixed) section: R endpoints opposite and Rk nonzero
 # across strip, with physical DtN matrices free of all edge Dirichlet poles.
 left=evaluate(sr,B.fromfraction(lo),False).v[0]
 right=evaluate(sr,B.fromfraction(hi),False).v[0]
 if left.sign()==right.sign():raise ArithmeticError('failed uniform bracket')
 cnts=[inertia(J.fixed(sr),J.fixed(B.fromfraction(x))) for x in [lo,hi]]
 if cnts!=[1,2]:raise ArithmeticError(f'first eigenfrequency identity unresolved: {cnts}')
 result=evaluate(sr,B.segment(lo,hi),True)
 result['Rk'].sign()
 if result['Q'].sign()!=1 or result['Qprime'].sign()!=-1:
  raise ArithmeticError('Q/Qprime signs not both certified')
 if F(result['Q'].lo,SCALE)<=F('0.0003174') or F(result['Qprime'].hi,SCALE)>=-F('0.0003'):
  raise ArithmeticError('requested stronger strict bounds unresolved')
 return {
  'center':str(center),'s_left':str(sl),'s_right':str(sh),
  'k_approx':str(k0),'k_left':str(lo),'k_right':str(hi),
  'bracket_residual_left':left.decimals(),'bracket_residual_right':right.decimals(),
  'inertia_at_endpoints':cnts,
  'Q_interval':result['Q'].decimals(),'Qprime_interval':result['Qprime'].decimals(),
  'Q_lower_exact':str(F(result['Q'].lo,SCALE)),
  'Qprime_upper_exact':str(F(result['Qprime'].hi,SCALE)),
  'proved_Q_gt_0_0003174':True,'proved_Qprime_lt_minus_0_0003':True,'elapsed_sec':round(time.time()-start,3),
  'scope':'continuous CLOSED s interval; first eigenfrequency root with physical 16-vertex DtN'
 }

if __name__=='__main__':
 out=[]
 for x in sys.argv[1:] or ['1']:
  print('CERTIFYING',x,flush=True)
  try:
   r=certify(F(x))
   out.append(r);print('CERTIFIED',json.dumps(r,ensure_ascii=False),flush=True)
  except Exception as e:
   print('UNRESOLVED',x,repr(e),flush=True)
   out.append({'center':x,'status':'UNRESOLVED','error':repr(e)})
 (Path(__file__).parent/'SECOND_ENGINE_RESULTS.json').write_text(json.dumps(out,indent=2)+'\n')

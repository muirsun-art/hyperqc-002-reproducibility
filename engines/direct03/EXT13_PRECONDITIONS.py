"""Exact rational interval DtN certificates for explicit, connected shape cones."""
from proof_checks import proof_require
from fractions import Fraction as F
from math import factorial

# Shape, upper bound for k1, lower bound for k2, cone distortion radius.
RAW = [
 ("B","1","2",".145",".290","1.40"),
 ("E","1","1",".196",".415","1.49"),
 ("S",".5",".5",".300",".576","1.35"),
 ("H","2","2",".115",".245","1.48"),
 ("J","3","3",".082",".173","1.48"),
 ("L",".5","1",".237",".463","1.37"),
 ("C","1","3",".115",".225","1.37"),
 ("V","1","5",".081",".155","1.35"),
]
ANCHORS = {name:((F(1),F(b),F(c)),F(upper),F(lower),F(radius))
           for name,b,c,upper,lower,radius in RAW}
MATCHES = [(((2,3),(5,6)), ((3,4),(5,7)), ((1,2),(4,5))),
           (((2,3),(5,6)), ((1,2),(4,5)), ((3,4),(5,7)))]
GRID = 10**30

def lower(x):
    return F(x*GRID//1,GRID)

def interval(a,b):
    return lower(a),-lower(-b)

def add(x,y):
    return x[0]+y[0],x[1]+y[1]

def neg(x):
    return -x[1],-x[0]

def product(x,y):
    ends=[a*b for a in x for b in y]
    return interval(min(ends),max(ends))

def reciprocal(x):
    proof_require(x[0]*x[1]>0, lambda: (x), location="EXT13_PRECONDITIONS.py:39")
    return interval(1/x[1],1/x[0])

def trig(x,offset):
    proof_require(0<x<=2, location="EXT13_PRECONDITIONS.py:43")
    terms=[(-1)**j*x**(2*j+offset)/factorial(2*j+offset) for j in range(20)]
    return interval(sum(terms),sum(terms[:-1]))

def inertia(p,k,matchings):
    adj={v:[] for v in range(1,17)}
    d={v:(F(0),F(0)) for v in adj}
    leaf=8
    for arm,match in zip(p,matchings):
        used={u for e in match for u in e}
        graph=[(u,v,2*arm) for u,v in match]
        for u in sorted(set(range(1,8))-used):
            graph.append((u,leaf,arm))
            leaf+=1
        for u,v,l in graph:
            s,c=trig(k*l,1),trig(k*l,0)
            off=product((k,k),reciprocal(s))
            diag=product(off,c)
            off_sq=product(off,off)
            d[u]=add(d[u],diag)
            d[v]=add(d[v],diag)
            adj[u].append((v,off_sq))
            adj[v].append((u,off_sq))
    proof_require(leaf==17, location="EXT13_PRECONDITIONS.py:66")
    pivots=[]
    def walk(u,previous):
        pivot=d[u]
        for v,off_sq in adj[u]:
            if v!=previous:
                pivot=add(pivot,neg(product(off_sq,reciprocal(walk(v,u)))))
        proof_require(pivot[0]*pivot[1]>0, lambda: ((p,k,u,pivot)), location="EXT13_PRECONDITIONS.py:73")
        pivots.append(pivot)
        return pivot
    walk(5,0)
    proof_require(len(pivots)==16, location="EXT13_PRECONDITIONS.py:77")
    margin=min(min(abs(a),abs(b)) for a,b in pivots)
    return sum(b<0 for a,b in pivots),margin

def distortion(p,q):
    r=[x/y for x,y in zip(p,q)]
    return max(r)/min(r)

def cone_label(p):
    for name,(q,_,_,r) in ANCHORS.items():
        if distortion(p,q)<r:
            return "U0_CONE_"+name
        if distortion(p,(q[0],q[2],q[1]))<r:
            return "U0_SWAPPED_CONE_"+name
    return "COMPONENT_NOT_CERTIFIED"

def main():
    T=[[int(c) for c in row] for row in
       ("0001110","0010011","0100101","1001001","1010100","1100010","0111000")]
    proof_require(all(T[i][j]==T[j][i] for i in range(7) for j in range(7)), location="EXT13_PRECONDITIONS.py:96")
    proof_require(all(sum(T[i][k]*T[k][j] for k in range(7))==1+2*(i==j)
               for i in range(7) for j in range(7)), location="EXT13_PRECONDITIONS.py:97")
    for pair_i,pair_ii in zip(*MATCHES):
        pi,pj=list(range(7)),list(range(7))
        for permutation,pairs in ((pi,pair_i),(pj,pair_ii)):
            for u,v in pairs:
                permutation[u-1],permutation[v-1]=v-1,u-1
        proof_require(all(T[i][pi[j]]==T[pj[i]][j] for i in range(7) for j in range(7)), location="EXT13_PRECONDITIONS.py:104")
    print("Exact T^2=2I+J and all three colour intertwining identities verified.")
    for name,(p,u,v,r) in ANCHORS.items():
        proof_require(u<v and 2*(r*u)**2<v*v, location="EXT13_PRECONDITIONS.py:107")
        observations=[inertia(p,k,match) for match in MATCHES for k in (u,v)]
        proof_require(all(count==2 for count,_ in observations), location="EXT13_PRECONDITIONS.py:109")
        print(name,tuple(map(str,p)),"k bounds",u,v,"radius",r,"negative counts",
              [n for n,_ in observations],"pivot margin times 10^8 rounded down",
              min(x for _,x in observations)*10**8//1)
    links=[("B","E"),("E","S"),("E","H"),("H","J"),("E","L"),("B","C"),("C","V")]
    for i,j in links:
        p,_,_,r=ANCHORS[i]
        q,_,_,s=ANCHORS[j]
        d=distortion(p,q)
        proof_require(d<r*s, location="EXT13_PRECONDITIONS.py:118")
        print("overlap",i,j,d,"<",r*s)
    print("Reflection fixes E,S,H,J; all reflected cones are in the same component.")

if __name__=="__main__":
    main()

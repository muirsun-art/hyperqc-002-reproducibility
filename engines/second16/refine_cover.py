"""Adaptive exact-rational recentering of pre-registered candidate polynomials.
The coefficients are untrusted numerical hints, not correctness assumptions.
"""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json,os,time,hashlib
from full_16vertex_taylor_engine import run_cell

PATH=Path(__file__).parent
DATA=json.loads((PATH/'UNTRUSTED_ROOT_CANDIDATES.json').read_text())['cells']

def recenter(parent,left,right):
    coeff=list(map(F,parent['k_coefficient_decimals']))
    old=F(parent['center']);mid=(left+right)/2;shift=mid-old
    new=[sum(coeff[i]*comb(i,j)*shift**(i-j) for i in range(j,len(coeff))) for j in range(len(coeff))]
    return dict(lo=str(left),hi=str(right),center=str(mid),radius=str((right-left)/2),k_coefficient_decimals=list(map(str,new)))

def split(parent,depth):
    lo,hi=F(parent['lo']),F(parent['hi'])
    division=2**depth
    return [recenter(parent,lo+(hi-lo)*i/division,lo+(hi-lo)*(i+1)/division) for i in range(division)]

if __name__=='__main__':
    ids=[int(i) for i in os.getenv('PARENTS','0').split(',')]
    dep=int(os.getenv('DEPTH','1'));out=[]
    for cid in ids:
        for k,c in enumerate(split(DATA[cid],dep)):
            print('SUBCELL',cid,k,'/',2**dep,c['lo'],c['hi'],flush=True)
            try:
                r=run_cell(cid,c);r['parent']=cid;r['sub_index']=k;r['split_depth']=dep
                print('PASS',cid,k,'Qlo',float(F(int(r['q_lower_num']),10**50)),'QprimeUpper',float(F(int(r['qprime_upper_num']),10**50)),flush=True)
            except Exception as e:
                r={'parent':cid,'sub_index':k,'split_depth':dep,'lo':c['lo'],'hi':c['hi'],'status':'UNRESOLVED','error':repr(e)}
                print('UNRESOLVED',cid,k,repr(e),flush=True)
            out.append(r)
            (PATH/f'REFINED_{dep}_{os.getenv("PARENTS","0").replace(",","_")}.json').write_text(json.dumps(out,indent=2)+'\n')

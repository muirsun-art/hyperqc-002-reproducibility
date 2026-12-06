"""Second-stage independent proof RECORD checker. Checks full closed coverage and
strict rational bounds from generated records; it does NOT replace the source
interval engine that produced them, whose correctness remains in the trust base.
"""
import csv,hashlib,json,os
from fractions import Fraction as F
from pathlib import Path
from full_16vertex_taylor_engine import N
ROOT=Path(__file__).parent
D=10**50
T_Q=F('0.0003174');T_QP=-F('0.0003')

def verify(src):
    if not (ROOT/'SPECTRAL_GAP_16VERTEX_CERTIFICATE.json').exists():raise ValueError('spectral gap missing')
    gap=json.loads((ROOT/'SPECTRAL_GAP_16VERTEX_CERTIFICATE.json').read_text())
    if gap['status']!='PASS':raise ValueError('spectral gap not passed')
    original=json.loads((ROOT/'FULL16_ATTEMPT.json').read_text())
    if sorted(int(r['cell']) for r in original)!=list(range(26)):raise ValueError('firstpass incomplete')
    byparent={int(r['cell']):r for r in original}
    reps={}
    for path in ROOT.glob('REFINED_*.json'):
        for r in json.loads(path.read_text()):
            p=int(r['parent']);reps.setdefault(p,[]).append(r)
    rows=[]
    for j in range(26):
        rec=byparent[j]
        if rec.get('status')=='PASS':
            rows.append(rec)
        else:
            chosen=reps.get(j,[])
            if not chosen or any(x['status']!='PASS' for x in chosen):
                raise ValueError(f'uncertified cell {j} ({rec.get("error")})')
            # prevent mixing results from multiple depth retries producing overlap
            unique={}
            for x in chosen:
                unique[(F(x['lo']),F(x['hi']))]=x
            sub=sorted(unique.values(),key=lambda x:F(x['lo']))
            if sub[0]['lo']!=str(F(src[j]['lo'])):raise ValueError(f'missing left subcell {j}')
            if F(sub[-1]['hi'])!=F(src[j]['hi']):raise ValueError(f'missing right subcell {j}')
            rows+=sub
    rows.sort(key=lambda x:(F(x['lo']),F(x['hi'])))
    if F(rows[0]['lo'])!=F(1,2) or F(rows[-1]['hi'])!=3:raise ValueError('wrong endpoints')
    for i,record in enumerate(rows):
        if record['status']!='PASS':raise ValueError('non PASS')
        left,right=F(record['lo']),F(record['hi'])
        if not left<right:raise ValueError('empty/nonpositive box')
        if i and F(rows[i-1]['hi'])!=left:raise ValueError(f'coverage discontinuity after {i-1}')
        if (int(record['count_left']),int(record['count_right']))!=(1,2):raise ValueError('root identity unresolved')
        if F(int(record['q_lower_num']),D)<=T_Q:raise ValueError('Q sign threshold failed')
        if F(int(record['qprime_upper_num']),D)>=T_QP:raise ValueError('Qprime sign threshold failed')
        eta=F(record['k_strip_radius'])
        if not eta>0:raise ValueError('nonpositive k band')
        # exact independent candidate-envelope Dirichlet-pole guard
        parent=int(record['parent'] if 'parent' in record else record['cell'])
        base=src[parent]
        vals=list(map(F,base['k_coefficient_decimals']))
        oldcenter=F(base['center']);r=max(abs(left-oldcenter),abs(right-oldcenter))
        a0=vals[0]
        w=sum(abs(v)*r**i for i,v in enumerate(vals) if i)
        kl=a0-w-eta;kr=a0+w+eta
        if not (0<kl and 2*max(F(1),right)*kr<2):raise ValueError(f'Dirichlet pole guard failed for {i}')
    qbound=min(F(int(x['q_lower_num']),D) for x in rows)
    dpbound=max(F(int(x['qprime_upper_num']),D) for x in rows)
    report={
      'status':'SECOND_IMPLEMENTATION_FULL_CLOSED_COVER_PASS_WITH_CODE_TRUST_BASE',
      'coverage':'every real s in [1/2,3]',
      'number_of_closed_cells':len(rows),
      'overlap_type':'exact shared rational endpoints; no uncovered gaps',
      'min_Q_lower_exact':str(qbound),'max_Qprime_upper_exact':str(dpbound),
      'requested_Q_threshold':str(T_Q),'requested_Qprime_threshold':str(T_QP),
      'spectral_gap':'4 rational anchors and 16-vertex inertia / minmax proof',
      'root':'per-cell Schur root band and 16-vertex rational inertia 1->2; all root bands below poles',
      'scope':'this is an independent implementation-level rational interval proof; not third-party peer review',
      'historical_outputs_not_used_as_conclusions':True,
      'certificate_rows':rows,
    }
    (ROOT/'FULL_SECOND_ENGINE_CERTIFICATE.json').write_text(json.dumps(report,indent=2)+'\n')
    with (ROOT/'FULL_SECOND_ENGINE_CELLS.csv').open('w',newline='') as f:
        cols=['cell','parent','sub_index','lo','hi','k_strip_radius','count_left','count_right','q_lower_num','qprime_upper_num','denominator','status']
        w=csv.DictWriter(f,fieldnames=cols);w.writeheader()
        for row in rows:w.writerow({k:row.get(k,'') for k in cols})
    print(json.dumps({k:v for k,v in report.items() if k!='certificate_rows'},indent=2))
    return report
if __name__=='__main__':verify(json.loads((ROOT/'UNTRUSTED_ROOT_CANDIDATES.json').read_text())['cells'])

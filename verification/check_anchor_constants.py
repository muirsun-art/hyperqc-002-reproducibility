"""Read-only AST cross-check of frozen rational anchor constants.
No imports/execution of author proof engines; checks cross-file equality only.
Does NOT certify inertia, cone inclusion, or Q and Q' intervals.
Run from repository root: python verification/check_anchor_constants.py
"""
import ast
from pathlib import Path
from fractions import Fraction as F

ROOT=Path(__file__).resolve().parents[1]

def assignment(path,name):
    tree=ast.parse(path.read_text(encoding='utf-8'),filename=str(path))
    for node in tree.body:
        if isinstance(node,ast.Assign) and any(isinstance(t,ast.Name) and t.id==name for t in node.targets):
            return node.value
    raise ValueError(f'missing assignment {name}: {path}')

def parse_literal_with_fraction(node):
    if isinstance(node,ast.Call) and isinstance(node.func,ast.Name) and node.func.id=='F' and 1 <= len(node.args) <= 2 and not node.keywords:
        return F(*(parse_literal_with_fraction(x) for x in node.args))
    if isinstance(node,(ast.List,ast.Tuple)):
        return [parse_literal_with_fraction(x) for x in node.elts]
    if isinstance(node,ast.Constant) and isinstance(node.value,(str,int)):
        return node.value
    raise ValueError(f'unexpected nonliteral anchor expression: {ast.dump(node)}')

src=ROOT/'engines/direct02/EXT13_PRECONDITIONS.py'
mid=ROOT/'engines/direct02/VERIFY_refined.py'
alt=ROOT/'engines/second16/spectral_gap_16vertex.py'
for p in (src,mid,alt):
    if not p.is_file():raise SystemExit(f'MISSING FROZEN SOURCE: {p}')
raw=parse_literal_with_fraction(assignment(src,'RAW'))
primary={name:(F(b),F(c),F(upper),F(lower),F(radius)) for name,b,c,upper,lower,radius in raw}
if len(primary)!=8 or set(primary)!=set('BESHJLCV'):
    raise SystemExit('FAIL: unexpected primary anchor table')
midraw=parse_literal_with_fraction(assignment(mid,'ANCHORS'))
main={(F(b),F(c),F(r)) for b,c,r in midraw}
expected={(b,c,r) for b,c,_,_,r in primary.values()}
expected|={(c,b,r) for b,c,r in list(expected)}
if main|{(c,b,r) for b,c,r in main} != expected:
    raise SystemExit('FAIL: VERIFY_refined cone anchors mismatch EXT13 full anchor table')
second=parse_literal_with_fraction(assignment(alt,'ANCHORS'))
if len(second)!=4:
    raise SystemExit('FAIL: unexpected second16 diagonal anchor count')
for name,s,u,v,r in second:
    b,c,u0,v0,r0=primary[name]
    if (b,c)!=(F(s),F(s)) or (F(u),F(v),F(r))!=(u0,v0,r0):
        raise SystemExit(f'FAIL: second16 diagonal anchor mismatch: {name}')
print('PASS: 8 EXT13 anchors; 8 direct02 base cones + reflections; 4 second16 diagonal anchor data agree')
print('SCOPE: input-data cross-check only; no interval or inertia proof executed')

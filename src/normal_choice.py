"""Paired normal-angle diagnostics for supplied nearest-face lists. Python 3.10+, no dependencies."""
from collections import Counter,defaultdict
from fractions import Fraction
import math,json

def _p90(values):
    x=sorted(values)
    j,r=divmod(9*(len(x)-1),10)
    if not r:
        return x[j]
    # Round only once so increasing an input cannot lower the percentile.
    value = ((10 - r) * Fraction(x[j]) + r * Fraction(x[j + 1])) / 10
    return float(value)

def _mixture(by_patch):
    sizes=[len(row) for row in by_patch.values()]
    common=math.lcm(*sizes)
    total=common*len(sizes)
    weighted=sorted((a,common//len(row)) for row in by_patch.values() for a in row)
    seen=0
    for a,w in weighted:
        seen+=w
        if 10*seen>=9*total:return a
    raise ValueError('empty patch')

def report(rows):
    """Rows are (patch_name, original_face_id, [(face_id, unsigned_angle_deg), ...]).
    Supply exactly all tied minima on the scoring support. Geometric search is upstream.
    """
    votes=Counter()
    samples=defaultdict(list)
    by_patch=defaultdict(list)
    for name,winner,tied in rows:
        if not isinstance(name,str) or not name or type(winner)!=int:raise ValueError('patch or winner')
        choices={}
        for face,angle in tied:
            if type(face)!=int or face<0 or face in choices:raise ValueError('face id')
            if type(angle) not in (int,float) or not 0<=angle<=90:raise ValueError('angle')
            choices[face]=float(angle)
        if winner not in choices:raise ValueError('selected face absent')
        low,high=min(choices),max(choices)
        votes['centers']+=1
        votes['ties']+=int(len(choices)>1)
        votes['changed']+=int(high!=winner)
        votes['spread_gt_1']+=int(max(choices.values())-min(choices.values())>1)
        for key,x in [('original',choices[winner]),('low',choices[low]),('high',choices[high]),
                      ('lower',min(choices.values())),('upper',max(choices.values()))]:
            samples[key].append(x)
        by_patch[name].append(choices[winner])
    if not votes['centers']:raise ValueError('empty comparison')
    return dict(**votes,**{k:_p90(v) for k,v in samples.items()},equal_patch=_mixture(by_patch),
                mean_p90=math.fsum(map(_p90,by_patch.values()))/len(by_patch))

def paired(first,second,first_ids,second_ids):
    """Second minus first. Provide independent ordered center IDs from each fit.
    Each (patch, center ID) identifies one site within each set of results.
    """
    first=list(first);second=list(second)
    def support(rows,ids):
        keys=[]
        for row,ident in zip(rows,ids,strict=True):
            if type(ident) not in (int,str) or ident=='':raise ValueError('invalid center identifier')
            keys.append((row[0],ident))
        if len(set(keys))!=len(keys):raise ValueError('duplicate center')
        return keys
    if support(first,first_ids)!=support(second,second_ids):raise ValueError('different center support or order')
    a,b=report(first),report(second)
    delta={k:b[k]-a[k] for k in ('original','low','high','equal_patch','mean_p90')}
    # Multiplying the two differences can underflow to zero.
    original, high = delta['original'], delta['high']
    return dict(**delta,lo=b['lower']-a['upper'],hi=b['upper']-a['lower'],
                reversal=(original < 0 < high or high < 0 < original))

def grid_example():
    """All triangles use (0,0,0), (2,0,0) and (0,y,z). Query (1,-2,-2), target z axis."""
    def row(ends):
        angles=[]
        for y,z in ends:
            # At q=(1,0,0), (p-q) dot (v-q) is zero on both edge vertices, -2*(y+z) on the third.
            if min(y,z)<0 or y+z==0:raise ValueError('projection condition')
            angles.append(math.degrees(math.acos(abs(y)/math.hypot(y,z))))
        seed=min(range(len(ends)),key=lambda i:(6+ends[i][0])**2+(6+ends[i][1])**2)
        return [('synthetic',seed,list(enumerate(angles)))]
    a=row([(0,2),(10,0)])
    b=row([(2,2)])
    return dict(fold=report(a),single=report(b),contrast=paired(a,b,[0],[0]))

if __name__=='__main__':print(json.dumps(grid_example(),indent=2,sort_keys=True))

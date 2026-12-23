"""Geometric part of the verifier. Data must be binary dyadic endpoints."""
import collections
import gzip
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run Python with assertions enabled.")

def tile(rect, cells):
    """Reconstruct a bisection tree from unordered leaves, using integer arithmetic."""
    if len(cells) == 1:
        assert cells[0] == rect
        return
    assert cells
    for d in (0, 2, 4):
        a, b = rect[d:d+2]
        if a==b:
            continue
        cut = (a+b)//2
        if cut*2 != a+b:
            continue
        if any(box[d] < cut < box[d+1] for box in cells):
            continue
        lower = [box for box in cells if box[d+1] <= cut]
        upper = [box for box in cells if box[d] >= cut]
        assert lower and upper and len(lower)+len(upper) == len(cells)
        tile(rect[:d+1]+(cut,)+rect[d+2:], lower)
        tile(rect[:d]+(cut,)+rect[d+1:], upper)
        return
    raise ValueError("Not a rectangular partition")

def dyadic(x):
    y = x*(1 << 45)
    assert y == int(y)
    return int(y)

def canonical(x):
    # Exactly the hexadecimal format of printf("%a") on the archived inputs.
    mant, exponent=x.hex().split("p")
    return mant.rstrip("0").rstrip(".")+"p"+exponent

def check(path, targets, expected=None):
    counts = collections.Counter()
    groups = collections.defaultdict(list)
    core = path.stem in ("core","mid","band","high","edge","merge")
    with gzip.open(path, 'rt', encoding='ascii') as src:
        for line in src:
            if core:
                *row,k,tag = line.split()
                side = 0
                assert tag in ("1","2","3","4")
            else:
                s,*row,k,tag = line.split()
                side = int(s)
                assert tag in ("C","D","V")
            assert len(row) == 6 and 0 <= int(k) <= 6
            vals = [float.fromhex(x) for x in row]
            assert row == list(map(canonical,vals))
            if path.stem=="edge" and tag=="4":
                assert 26.5<=vals[0]<=vals[1]<=31
                assert 279/256<=vals[4]<=vals[5]<=290/256
            box = tuple(map(dyadic,vals))
            idx = max(-1 if core else -2, box[0].bit_length()-46)
            sub = 0
            if core:
                cuts = (1,1.25,1.625) if idx>=2 else (.5,1,1.75)
                sub = sum(vals[4]>=x for x in cuts)
            key = side,idx,sub
            rect = targets[key]
            for j in (0,2,4):
                if rect[j]==rect[j+1]:
                    assert box[j]==box[j+1]==rect[j]
                else:
                    assert rect[j]<=box[j]<box[j+1]<=rect[j+1]
            groups[key].append(box)
            counts[side,tag] += 1
    assert groups.keys() == targets.keys()
    for key in groups:
        tile(targets[key],groups[key])
    print(path.name, "covered",len(groups),"rectangles with",sum(counts.values()),"leaves.")
    print(sorted(counts.items()))
    if expected is not None:
        assert sum(counts.values())==expected

def chart_targets(ranges):
    targets={}
    for side, coords, p in ranges:
        for i in range(-2,p):
            bounds = (0., .5) if i == -2 else (2.**i, 2.**(i+1))
            targets[side,i,0] = tuple(map(dyadic,bounds + coords))
    return targets

def fold_targets(start,end,shape=(.328125,1.8125)):
    targets={}
    for i in range(start,end):
        s = (0,1) if i==-1 else (2**i,2**(i+1))
        z = (.5,1,1.25,1.625,2) if i>=2 else (.03125,.5,1,1.75,4)
        for j in range(4):
            targets[0,i,j] = tuple(map(dyadic,s+shape+(z[j],z[j+1])))
    return targets

if __name__=='__main__':
    base = Path(__file__).resolve().parents[1]/'checks'
    check(base/'direction.gz',chart_targets(((1,(0,.8125,-1,1.125),10),
                                             (2,(.8125,4,-.15625,1.25),16))),231491)
    check(base/'left.gz',chart_targets(((2,(.75,3.,0.,.5),16),)),48818)
    check(base/'right.gz',chart_targets(((1,(.5,.921875,.5,1),12),)),73719)
    check(base/'core.gz',fold_targets(-1,2),301541)

    check(base/'band.gz',fold_targets(2,5,(1,1.8125)),49043)
    check(base/'high.gz',fold_targets(5,12,(1,1.8125)),366)
    check(base/'edge.gz',fold_targets(2,5,(1,1)),1603)

    merge=fold_targets(5,6,(1-3/2048,1))
    merge.update(fold_targets(6,12,(1-1/1024,1)))
    check(base/'merge.gz',merge,348)
    check(base/'mid.gz',fold_targets(2,5),519109)

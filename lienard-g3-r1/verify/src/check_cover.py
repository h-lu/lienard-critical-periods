"""Exact rational check of the rectangles, strict inequalities and common boundary."""
from fractions import Fraction as Q
from pathlib import Path
from collections import Counter
import sys


def decode(s):
    return Q(float.fromhex(s))


def check_cover(path):
    parts = {1: [], 2: []}
    counts = Counter()
    margins = {'I': [], 'D': []}
    for row in Path(path).read_text().splitlines():
        mode, a, b, c, d, steps, rule, f0, f1, g0, g1 = row.split()
        side = int(mode)
        x, X, y, Y, u, U, v, V = map(decode, [a, b, c, d, f0, f1, g0, g1])
        assert x < X and y < Y and u <= U and v <= V
        assert int(steps) in (64,128,256,512,1024,2048,4096)
        if rule == 'I':
            assert u > 0 or U < 0
            margins['I'].append(max(u,-U))
        else:
            assert rule == 'D' and (v > 0 if side == 1 else V < 0)
            margins['D'].append(v if side == 1 else -V)
        if y <= Q(3,4) <= Y:
            assert U < 0
        counts[side,rule] += 1
        parts[side].append((x,X,y,Y))
    for side, width, bottom, top in [(1,192,0,Q(3,4)),(2,4096,Q(3,4),3)]:
        events = {}
        for x, X, y, Y in parts[side]:
            assert 0 <= x < X <= width and bottom <= y < Y <= top
            events.setdefault(x,[]).append((1,y,Y))
            events.setdefault(X,[]).append((-1,y,Y))
        coords=sorted(events)
        assert coords[0] == 0 and coords[-1] == width
        open_intervals=Counter()
        for t in coords:
            for jump,y,Y in events[t]:
                open_intervals[y,Y]+=jump
                assert open_intervals[y,Y]>=0
                if not open_intervals[y,Y]:
                    del open_intervals[y,Y]
            if t == width:
                assert not open_intervals
                break
            right=bottom
            for (y,Y),number in sorted(open_intervals.items()):
                assert number == 1 and y == right
                right=Y
            assert right == top
        print(f'{side}: [0,{width}] x [{bottom},{top}], I={counts[side,"I"]}, '
              f'D={counts[side,"D"]}, boundary negative, no gap or interior overlap.')
    for kind,items in margins.items():
        print(f'Minimum strict test margin ({kind}) {float(min(items)):.8e}')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled.')
    check_cover(sys.argv[1])

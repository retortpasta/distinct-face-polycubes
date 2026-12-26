"""Classify reduced grids and search their integer stretches. Standard Python 3.10+."""
from collections import Counter, defaultdict
from itertools import product, permutations, accumulate
from pathlib import Path
from math import prod
import json
import sys

ROOT = Path(__file__).resolve().parent
BOXES = ((2,2,2), (2,2,3), (2,2,4), (2,3,3))
DIRS = ((1,0,0), (0,1,0), (0,0,1), (-1,0,0), (0,-1,0), (0,0,-1))


def add(p, v):
    return p[0]+v[0], p[1]+v[1], p[2]+v[2]


def components(points):
    remaining = set(points)
    while remaining:
        front = [remaining.pop()]
        part = set(front)
        while front:
            p = front.pop()
            for v in DIRS:
                q = add(p, v)
                if q in remaining:
                    part.add(q)
                    remaining.remove(q)
                    front.append(q)
        yield part


def patches(s):
    by_plane = defaultdict(list)
    for p in s:
        for j, v in enumerate(DIRS):
            if add(p, v) not in s:
                by_plane[j, p[j % 3]].append(p)
    for (j, _), plane in sorted(by_plane.items()):
        for face in components(plane):
            yield j % 3, face


def offsets(dims):
    return (0, dims[0], dims[0]+dims[1])


def polynomials(s, dims):
    # A strip variable has a distinct index even when its width equals another.
    start = offsets(dims)
    for axis, face in patches(s):
        i, j = (k for k in range(3) if k != axis)
        yield tuple(sorted((start[i]+p[i], start[j]+p[j]) for p in face))


def images(s):
    end = tuple(map(max, zip(*s)))
    for perm in permutations(range(3)):
        for flip in product((0,1), repeat=3):
            yield tuple(sorted(tuple(end[i]-p[i] if flip[i] else p[i] for i in perm)
                               for p in s))


def canonical(s):
    return min(images(s))


def grids(dims):
    # Bit slices support two cheap tests before forming actual point sets.
    box = list(product(*map(range, dims)))
    slices = [[sum(1 << b for b,p in enumerate(box) if p[i] == j)
               for j in range(d)] for i,d in enumerate(dims)]
    steps = (dims[1]*dims[2], dims[2], 1)
    tests = [(a,b,step) for axis,step in zip(slices,steps)
             for a,b in zip(axis,axis[1:])]
    outer = [layer for axis in slices for layer in (axis[0],axis[-1])]
    seen = set()
    stats = Counter()
    for mask in range(1 << len(box)):
        if any(not mask & layer for layer in outer):
            continue
        # Each change of slice gives at least one internal face, two if
        # both gains and losses occur. Six supporting planes are external.
        count = 6
        for a,b,step in tests:
            left, right = mask & a, (mask & b) >> step
            if left == right:
                break
            count += 1 + int(bool(left & ~right) and bool(right & ~left))
        else:
            if count > 11:
                continue
            s = {p for i,p in enumerate(box) if mask & (1 << i)}
            if len(next(components(s))) != len(s):
                continue
            polys = tuple(sorted(polynomials(s, dims)))
            if len(polys) > 11:
                continue
            stats['connected'] += 1
            if len(set(polys)) < len(polys):
                continue
            stats['eligible'] += 1
            # Canonicalize only among permutations that leave dims sorted.
            key = min(t for t in images(s)
                      if tuple(map(max, zip(*t))) == tuple(d-1 for d in dims))
            seen.add(key)
    stats['boxes'] = 1 << len(box)
    stats['classes'] = len(seen)
    return sorted(seen), dict(stats)


def expand(s, dims, widths):
    cuts = [list(accumulate(widths[t:t+d], initial=0)) for t,d in zip(offsets(dims),dims)]
    return {q for p in s for q in product(*(range(c[j], c[j+1]) for c,j in zip(cuts,p)))}


def assignments(n, monomials, limit):
    # Enumerate positive widths with a sum of monomials at most limit.
    # At each stage all unset widths have their smallest possible value 1.
    by_var = [[] for i in range(n)]
    for term in monomials:
        for j in term:
            by_var[j].append(tuple(i for i in term if i != j))
    w = [1]*n
    def visit(j, left):
        if j == n:
            yield tuple(w), limit-left
            return
        slope = sum(prod(w[i] for i in t) for t in by_var[j])
        for delta in range(left//slope+1):
            w[j] = delta+1
            yield from visit(j+1, left-slope*delta)
        w[j] = 1
    if limit >= len(monomials):
        yield from visit(0, limit-len(monomials))


def search(s, dims, cap=None):
    polys = sorted(polynomials(s, dims), key=len)
    cubes = [tuple(i+t for i,t in zip(p,offsets(dims))) for p in s]
    surface = [term for poly in polys for term in poly]
    hits = {}
    tested = 0
    for w, cost in assignments(sum(dims), surface if cap is None else cubes,
                               66 if cap is None else cap):
        if cap is None and cost != 66:
            continue
        tested += 1
        areas = set()
        for poly in polys:
            a = sum(w[i]*w[j] for i,j in poly)
            if a in areas:
                break
            areas.add(a)
        else:
            solid = expand(s, dims, w)
            key = canonical(solid)
            hits.setdefault(key, (w, sorted(areas)))
    return hits, tested


def run():
    data = []
    results = {}
    stages = {}
    counts = Counter()
    for dims in BOXES:
        reps, stats = grids(dims)
        stages['x'.join(map(str,dims))] = stats
        for s in reps:
            f = len(list(patches(s)))
            cap = {9:25, 10:18, 11:19}[f]
            hits, total = search(s, dims, cap)
            counts[f, 'trials'] += total
            row = dict(box=dims, cells=s, faces=f, trials=total)
            if f == 11:
                matches, exact = search(s, dims)
                counts[66, 'trials'] += exact
                row['area66_trials'] = exact
                if not matches.keys() <= hits.keys():
                    raise ValueError('additional solutions at area 66')
            data.append(row)
            for key,(w,areas) in hits.items():
                if key in results:
                    raise ValueError('repeated reduced form')
                results[key] = dict(template=len(data), widths=w, areas=areas,
                                    volume=len(key), cells=key)
                counts[f, len(key)] += 1
    for b, stats in stages.items():
        print(b, stats)
    print('By face count and volume or search budget')
    for item,value in sorted(counts.items(), key=str):
        print(item, value)
    ordered = sorted(results.values(),key=lambda d:(len(d['areas']),d['volume'],d['areas']))
    return {'templates': data, 'solutions': ordered}


if __name__ == '__main__':
    if sys.argv[1:] not in ([], ['--write']):
        sys.exit('Usage: python3 census.py [--write]')
    for name, rows in run().items():
        path = ROOT/'data'/(name+'.jsonl')
        text = ''.join(json.dumps(row,separators=(',',':'))+'\n' for row in rows)
        if sys.argv[1:]:
            path.write_text(text)
        elif path.read_text() != text:
            raise ValueError(f'difference in {path}')
        print(len(rows), name)

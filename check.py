"""Check vertex links, count faces by flood fill, and audit the orbit census."""
import itertools as it
import json
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
AXES = ((1,0,0),(0,1,0),(0,0,1))
DIRS = AXES + ((-1,0,0),(0,-1,0),(0,0,-1))


def add(p, q):
    return (p[0]+q[0], p[1]+q[1], p[2]+q[2])


def require(test, message):
    if not test:
        raise ValueError(message)


def component(seed, graph):
    reached, fringe = {seed}, [seed]
    while fringe:
        for v in graph(fringe.pop()):
            if v not in reached:
                reached.add(v)
                fringe.append(v)
    return reached


def check(shape):
    cells = set(shape)
    require(len(cells)==len(shape), 'duplicate cube')
    def adjacent(p):
        return (q for u in DIRS if (q := add(p,u)) in cells)
    require(component(min(cells), adjacent)==cells, 'disconnected solid')

    patches = defaultdict(set)
    links = defaultdict(lambda: defaultdict(set))
    edges = defaultdict(list)
    for p in cells:
        for d,u in enumerate(DIRS):
            if add(p,u) in cells:
                continue
            i = d%3
            q = add(p,u) if d<3 else p
            patches[d,q[i]].add(p)
            a,b = AXES[(i+1)%3], AXES[(i+2)%3]
            cycle = [q,add(q,a),add(add(q,a),b),add(q,b)]
            for k,x in enumerate(cycle):
                y,z = cycle[k-1],cycle[(k+1)%4]
                links[x][y].add(z)
                links[x][z].add(y)
                edges[tuple(sorted([x,y]))].append((p,d))

    faces = Counter()
    for plane in patches.values():
        def neighbors(p):
            return (q for u in DIRS if (q := add(p,u)) in plane)
        while plane:
            patch = component(min(plane),neighbors)
            faces[len(patch)] += 1
            plane.difference_update(patch)
    require(max(faces.values())==1, f"repeated face areas {faces}")
    for link in links.values():
        require(all(len(a)==2 for a in link.values()), 'bad link degree')
        require(component(min(link),link.get)==set(link), 'disconnected link')
    surface = defaultdict(set)
    for pair in edges.values():
        require(len(pair)==2, 'bad edge')
        a,b = pair
        surface[a].add(b)
        surface[b].add(a)
    require(component(min(surface),surface.get)==set(surface), 'multiple boundary components')
    chi = len(links) - len(edges) + len(surface)
    require(chi==2, 'boundary not a sphere')
    return sorted(faces)


def normalize(points):
    points = list(points)
    a,b,c = map(min,zip(*points))
    return tuple(sorted((x-a,y-b,z-c) for x,y,z in points))


def orbit(shape):
    right,left = set(),set()
    for perm in it.permutations(range(3)):
        inversions = sum(a>b for a,b in it.combinations(perm,2))
        i,j,k = perm
        for a,b,c in it.product((-1,1),repeat=3):
            image = normalize((a*p[i],b*p[j],c*p[k]) for p in shape)
            (right if a*b*c*(-1)**inversions==1 else left).add(image)
    return right,left


def catalogue():
    return [json.loads(line) for line in (ROOT/'data/solutions.jsonl').read_text().splitlines()]


def showcase():
    # Place all three solids on a broad bottom face for viewing or printing.
    nine = {(x,y,0) for x in range(5) for y in range(2)}
    nine.update((x,0,z) for x in range(3) for z in range(1,5))
    ten = {(0,0,z) for z in range(7)} | {(0,1,0)}
    ten.update((x,y,0) for x in range(5) for y in (2,3))
    eleven = {(x,0,0) for x in range(7)} | {(6,1,0),(6,2,0)}
    eleven.update((5,y,z) for y in (1,2) for z in range(5))
    return {9:nine, 10:ten, 11:eleven}


if __name__ == '__main__':
    rows = catalogue()
    require([(len(r['areas']),r['volume']) for r in rows] ==
            [(9,22),(9,23),(10,18),(11,19),(11,19),(11,19)], 'census')
    for r in rows:
        s = list(map(tuple,r['cells']))
        require(len(s)==r['volume'] and check(s)==r['areas'], 'wrong entry')
        right,left = orbit(s)
        require(len(right|left)==48 and min(right|left)==tuple(s), 'orbit')
    for f,s in showcase().items():
        require(check(s)==next(r['areas'] for r in rows if len(r['areas'])==f),
                'showcase area list')
        require(min(set.union(*orbit(s)))==tuple(map(tuple,next(
            r['cells'] for r in rows if len(r['areas'])==f))), 'showcase solid')
    print('Six representatives and three displayed examples verified')

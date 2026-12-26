"""Independent enumeration by two heights over a ternary planar diagram."""
from collections import defaultdict
from itertools import product, combinations
from check import ROOT, orbit, require
import json


def neighbors(p):
    x, y = p
    return {(x+1,y), (x-1,y), (x,y+1), (x,y-1)}


def groups(points):
    pool = points.copy()
    while pool:
        blob = {pool.pop()}
        while True:
            more = set.union(*(neighbors(p) for p in blob)) & pool
            if not more:
                break
            pool -= more
            blob |= more
        yield blob


def side_faces(base, top):
    # Store each face as a set of (horizontal index, vertical strip).
    walls = defaultdict(set)
    for level, floor in enumerate([base, top]):
        for i,j in floor:
            for sign in (-1,1):
                if (i+sign,j) not in floor:
                    walls[i,sign].add((j,level))
    return [sorted(part) for wall in walls.values() for part in groups(wall)]


def transpose(s):
    return {(j,i) for i,j in s}


def diagrams(p, q):
    grid = list(product(range(p),range(q)))
    for values in product((0,1,2),repeat=p*q):
        cols = [values[i:i+q] for i in range(0,p*q,q)]
        rows = list(zip(*cols))
        if any(not any(line) for line in cols+rows):
            continue
        if any(a==b for lines in [cols,rows] for a,b in zip(lines,lines[1:])):
            continue
        high = {cell for cell,t in zip(grid,values) if t==2}
        low = {cell for cell,t in zip(grid,values) if t==1}
        base = low|high
        if any(len(list(groups(s))) != 1 for s in (low,high,base)):
            continue
        fx = side_faces(base,high)
        fy = side_faces(transpose(base),transpose(high))
        if min(len(fx),len(fy)) < 3 or len(fx)+len(fy) > 8:
            continue
        if any(len(set(map(tuple,w))) < len(w) for w in (fx,fy)):
            continue
        # Factor out planar isometries only. A second choice of vertical
        # direction is deliberately retained as an independent check.
        if any(tuple(a for line in t for a in line)<values
               for m in ([cols, rows] if p==q else [cols])
               for r in [m, m[::-1]] for t in [r, [line[::-1] for line in r]]):
            continue
        yield high,low,fx,fy


def model(high, low, x, y, h, d):
    return {(i,j,k) for a,b in high|low
            for i in range(sum(x[:a]),sum(x[:a+1]))
            for j in range(sum(y[:b]),sum(y[:b+1]))
            for k in range(h+(d if (a,b) in high else 0))}


def scan(p, q, high, low, fx, fy, cap):
    # A connected footprint of width W and depth D has area at least
    # W+D-1. The higher part adds at least one cube to this. At area
    # 66 we instead have a bottom face of area at most 11.
    bound = cap if cap else 12
    for cuts in combinations(range(1,bound+1), p+q):
        sizes = tuple(b-a for a,b in zip((0,)+cuts, cuts))
        x, y = sizes[:p], sizes[p:]
        a = sum(x[i]*y[j] for i,j in high)
        b = sum(x[i]*y[j] for i,j in low)
        c = a+b
        if a==b or (cap and c+a>cap) or (not cap and c>11):
            continue
        sides = [(sum(w[i] for i,j in face if j==0),
                  sum(w[i] for i,j in face if j==1))
                 for w,walls in [(y,fx),(x,fy)] for face in walls]
        if len(set(sides)) != len(sides):
            continue
        # A wall with coefficients (u,v) has area u*h + v*d.
        R = sum(u for u,v in sides)
        D = sum(v for u,v in sides)
        limit = (cap-a)//c if cap else (66-2*c-D)//R
        for h in range(1,limit+1):
            if cap:
                ds = range(1, (cap-h*c)//a+1)
            else:
                d,r = divmod(66-2*c-h*R, D)
                ds = [] if r else [d]
            for d in ds:
                areas = {a,b,c} | {h*u+d*v for u,v in sides}
                if len(areas)==len(sides)+3:
                    yield model(high,low,x,y,h,d)


def representative(s):
    return min(set.union(*orbit(s)))


def read(name):
    return [json.loads(line) for line in (ROOT/'data'/name).read_text().splitlines()]


if __name__ == '__main__':
    templates, small, consecutive = set(), set(), set()
    count = 0
    for p,q in [(2,2),(2,3),(2,4),(3,3)]:
        for high,low,fx,fy in diagrams(p,q):
            count += 1
            templates.add(representative(model(high,low,[1]*p,[1]*q,1,1)))
            k = len(fx)+len(fy)+3
            args = (p,q,high,low,fx,fy)
            small.update(map(representative,scan(*args,{9:25,10:18,11:19}[k])))
            if k==11:
                consecutive.update(map(representative,scan(*args,None)))
    require(templates == {representative(list(map(tuple,r['cells'])))
                          for r in read('templates.jsonl')}, 'template mismatch')
    require(small == {tuple(map(tuple,r['cells'])) for r in read('solutions.jsonl')},
            'volume search mismatch')
    require(consecutive == {tuple(map(tuple,r['cells'])) for r in read('solutions.jsonl')
                            if r['areas']==list(range(1,12))}, 'consecutive mismatch')
    print(count, 'planar diagrams,', len(templates), 'templates,',
          len(small), 'small classes,', len(consecutive), 'consecutive class')

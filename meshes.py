"""Read the binary STLs, recover cells by column parity, and compare oriented surfaces."""
import struct
from collections import Counter
from check import ROOT, AXES, DIRS, add, check, require, showcase


def verify(path, model):
    count=2*sum(check(model))
    data=path.read_bytes()
    require(len(data)==84+50*count and struct.unpack_from('<I',data,80)==(count,), 'mesh size')
    facets=Counter()
    for row in struct.iter_unpack('<12fH',data[84:]):
        u=row[:3]
        require(u in DIRS and all(x%10==0 for x in row[3:-1]), 'mesh scale or normal')
        a,b,c=[tuple(int(x/10) for x in row[k:k+3]) for k in (3,6,9)]
        v=[y-x for x,y in zip(a,b)]
        w=[y-x for x,y in zip(a,c)]
        require(tuple(v[i-2]*w[i-1]-w[i-2]*v[i-1] for i in range(3))==u,'winding')
        facets[u,tuple(sorted([a,b,c]))]+=1
    base=Counter()
    for u,tri in facets:
        if u[2]:
            base[tuple(map(min,zip(*tri)))]+=1
    require(all(n==2 for n in base.values()),'duplicate or missing cap triangles')
    cells=set()
    for x,y in {(i,j) for i,j,k in base}:
        levels=sorted(k for i,j,k in base if i==x and j==y)
        require(len(levels)%2==0,'open column')
        for lo,hi in zip(levels[::2],levels[1::2]):
            cells.update((x,y,z) for z in range(lo,hi))
    require(cells==model,'coordinate check')
    expected=Counter()
    for p in cells:
        for j,u in enumerate(DIRS):
            if add(p,u) in cells:
                continue
            q=add(p,u) if j<3 else p
            a,b=[add(q,t) for t in AXES if abs(sum(x*y for x,y in zip(t,u)))==0]
            corner=tuple(i+k-m for i,k,m in zip(a,b,q))
            for t in (a,b):
                expected[u,tuple(sorted((q,t,corner)))]+=1
    require(expected==facets,'triangle set')
    print(path.name, count, 'oriented triangles, verified')


if __name__=='__main__':
    for f,model in showcase().items():
        verify(ROOT/'assets'/f'faces-{f}.stl',model)

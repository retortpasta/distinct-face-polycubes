"""Check finite volume certificates and the affine families in the manuscript."""
from census import expand, polynomials, patches
from check import require, check

BOX9 = ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(1,0,0))
BOX10 = ((0,0,0),(0,0,1),(0,0,2),(0,1,0),(1,0,2))
BOX11 = ((0,0,0),(0,0,1),(0,0,2),(0,1,0),(0,1,2),(0,2,0),(1,0,2),(1,1,2))
# Widths (1,b,1,d,e,f) for volumes missed by the two arithmetic progressions.
EXCEPTIONS = {22:(4,1,3,2), 23:(4,4,2,1), 26:(4,1,3,4), 30:(4,1,3,6),
              32:(6,1,3,4), 35:(9,1,3,1), 36:(8,1,3,3), 39:(5,1,3,9),
              41:(7,1,3,7), 45:(3,1,7,5)}


def linear(grid, w, var, volume, step):
    dims = tuple(v+1 for v in map(max,zip(*grid)))
    s = expand(grid,dims,w)
    require(len(s)==volume,'initial volume')
    inc = list(w)
    inc[var] += 1
    require(len(expand(grid,dims,inc))==volume+step,'volume slope')
    # Both volume and all areas are affine in any one width.
    lines = [(sum(w[i]*w[j] for i,j in p),
              sum(w[i+j-var] for i,j in p if var in (i,j)))
             for p in polynomials(grid,dims)]
    require(sorted(a for a,b in lines)==check(s),'initial areas')
    bad = set()
    for k,(a,b) in enumerate(lines):
        for c,d in lines[:k]:
            if b!=d and (c-a)%(b-d)==0 and (c-a)//(b-d)>=0:
                bad.add(volume+step*((c-a)//(b-d)))
    return bad


def stairs(f):
    m = (f-5)//2 if f%2 else (f-4)//2
    y = list(range(m,0,-1)) if f%2 else [m-1]+list(range(m-1,0,-1))
    z = [2]*(m-1)+[1] if f%2 else [2]+[1]*(m-1)
    return {(i,j,k) for i in range(m) for j in range(y[i]) for k in range(z[i])}


if __name__=='__main__':
    require(not linear(BOX10,(1,4,1,6,1,1,2),5,18,1),'ten faces')
    require(not linear(BOX11,(1,1,1,2,6,1,4,1),4,19,1),'eleven faces')
    even = linear(BOX9,(1,8,1,2,2,2),1,28,2)
    odd = linear(BOX9,(1,6,1,2,2,3),1,27,2)
    require(set(EXCEPTIONS)=={22,23,26}|even|odd,'exceptions')
    for v,(b,d,e,f) in EXCEPTIONS.items():
        s = expand(BOX9,(2,2,2),(1,b,1,d,e,f))
        require(len(s)==v and len(check(s))==9,'finite certificate')
    for f in range(9,81):
        s = stairs(f)
        dims = tuple(v+1 for v in map(max,zip(*s)))
        require(len(set(polynomials(s,dims)))==len(list(patches(s)))==f,'staircase')
    print('All affine and finite volume certificates verified. Staircases tested to 80 faces.')

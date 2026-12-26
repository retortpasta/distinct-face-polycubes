"""Render the three minima and export the exact outside triangles at 10 mm per unit."""
import struct
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle
from matplotlib.colors import to_rgb
import numpy as np
from check import AXES, DIRS, ROOT, add, check, showcase

OUT = ROOT/'assets'
OUT.mkdir(exist_ok=True)
plt.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans','font.size':12})
ink = '#112d42'
teal, ochre = '#419aab', '#ffa052'

def squares(s):
    for p in sorted(s):
        for j,u in enumerate(DIRS):
            if add(p,u) in s:
                continue
            i=j%3
            q=add(p,u) if j<3 else p
            a,b=AXES[(i+1)%3],AXES[(i+2)%3]
            if j>=3:
                a,b=b,a
            yield p,u,i,[q,add(q,a),add(add(q,a),b),add(q,b)]


def mesh(s):
    facets=[]
    for p,u,i,quad in squares(s):
        for k in (1,2):
            pts=10*np.array([quad[0],quad[k],quad[k+1]])
            facets.append(struct.pack('<12fH',*u,*pts.flat,0))
    assert len(facets)==2*sum(check(s))
    meta=f'Yusuke Saito | {len(s)} unit cubes | scale 10 mm'.encode().ljust(80)
    (OUT/f'faces-{len(check(s))}.stl').write_bytes(meta+struct.pack('<I',len(facets))+b''.join(facets))


def render(ax,s,view):
    view = np.array(view,dtype=float)
    view /= np.linalg.norm(view)
    right = np.cross([0,0,1],view)
    right /= np.linalg.norm(right)
    proj = np.array([right,np.cross(view,right)]).T
    faces = sorted(squares(s), key=lambda f:np.dot(f[0],np.sign(view)))
    for p,u,i,quad in faces:
        if np.dot(u,view)<0:
            continue
        seams = []
        for a,b in zip(quad,quad[1:]+quad[:1]):
            v = tuple(np.array(a)+b-2*np.array(p)-np.ones(3,dtype=int)-u)
            seams.append(add(p,v) in s and add(add(p,v),u) not in s)
        verts = np.array(quad)@proj
        color = np.array(to_rgb(ochre if p[2]>0 else teal))*[.72,.88,1][i]
        ax.add_patch(Polygon(verts,facecolor=color,edgecolor=color,linewidth=.4,zorder=1))
        for k,seam in enumerate(seams):
            ax.plot(*verts[[k,(k+1)%4]].T,color=('white' if seam else ink),
                    alpha=(.55 if seam else 1),lw=(.48 if seam else .95),
                    solid_capstyle='round',zorder=1)
    ax.set_aspect('equal')
    ax.autoscale(tight=True)
    ax.margins(.04)
    ax.axis('off')


def save(fig,name):
    for ext in ['png','pdf']:
        fig.savefig(OUT/(name+'.'+ext),dpi=175,bbox_inches='tight',pad_inches=.05,
                    metadata={'Creator':'Yusuke Saito'})
    plt.close(fig)


def main():
    fig = plt.figure(figsize=(10,3.45))
    for j,(n,s) in enumerate(showcase().items()):
        mesh(s)
        ax = fig.add_axes([j/3+.005,.14,.32,.84])
        render(ax,s,[(.7,1.13,.80),(1.32,-1.15,1.15),(1,-1.70,1.10)][j])
        fig.text((j+.5)/3,.05,f'{n} faces   /   {len(s)} cubes',color=ink,weight='bold',size=13,ha='center')
    save(fig,'gallery')
    fig,axes = plt.subplots(1,3,figsize=(10,2.4),gridspec_kw={'width_ratios':[5,5,7]})
    for ax,(n,s) in zip(axes,showcase().items()):
        W,D = (max(p[i] for p in s)+1 for i in (0,1))
        for x in range(W):
            for y in range(D):
                h = sum(a==x and b==y for a,b,c in s)
                color = ochre if h>1 else (teal if h else '#e9eff1')
                ax.add_patch(Rectangle((x,y),1,1,facecolor=color,edgecolor='white',lw=1.15))
                if h:
                    ax.text(x+.5,y+.5,str(h),weight='bold',color=ink if h>1 else 'white',
                            va='center',ha='center',size=14)
        ax.set(xlim=(0,W),ylim=(0,D),aspect='equal')
        ax.axis('off')
        ax.set_title(f'{n} faces',color=ink,size=14,pad=8)
    save(fig,'plans')


if __name__=='__main__':
    main()

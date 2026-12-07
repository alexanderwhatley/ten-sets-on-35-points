"""Finite circle realizations with exact halfplane counts on integer points."""
from pathlib import Path
from math import cos,sin,pi
import sys,json
from ring_bounds import expand,behavior

class Box:
    __slots__=('xlo','xhi','ylo','yhi','count','left','right','points')
    def __init__(self,points):
        xs,ys=zip(*points);self.xlo=min(xs);self.xhi=max(xs);self.ylo=min(ys);self.yhi=max(ys);self.count=len(points)
        self.left=self.right=None;self.points=None
        if len(points)<=8:self.points=points;return
        h=len(points)//2;self.left=Box(points[:h]);self.right=Box(points[h:])
    def query(self,A,B,C):
        lo=A*(self.xlo if A>=0 else self.xhi)+B*(self.ylo if B>=0 else self.yhi)+C
        if lo>0:return 0,0
        hi=A*(self.xhi if A>=0 else self.xlo)+B*(self.yhi if B>=0 else self.ylo)+C
        if hi<0:return self.count,0
        if self.points is not None:
            vals=[A*x+B*y+C for x,y in self.points];return sum(v<0 for v in vals),sum(v==0 for v in vals)
        a,b=self.left.query(A,B,C);c,d=self.right.query(A,B,C);return a+c,b+d

def finite(T,n,delta=0):
    # Rounding serves only to produce finite integer coordinates. The
    # halfplane tests below make no assumptions about floating-point accuracy.
    x,b,e,L,_=expand(T,n); ang=2*pi/L;mag=10**13;pts=[]
    for v,bias in zip(x,b):
        rad=mag/(1+ang*ang*(bias+delta)/2)
        pts.append((round(rad*cos(ang*v)),round(rad*sin(ang*v))))
    tree=Box(pts);k=T['k'];seen=set();bad=[]
    for i,row in enumerate(e):
        for w in row:
            j=(i+w)%n
            if (i,j) in seen or i==j:raise ValueError('duplicate')
            seen.add((i,j));xi,yi=pts[i];xj,yj=pts[j];A,B=yi-yj,xj-xi
            low,zero=tree.query(A,B,-A*xi-B*yi)
            if (low,zero)!=(k-1,2):bad.append((i,w,low,zero))
    return pts,bad

if __name__=='__main__':
 for k in map(int,sys.argv[1:]):
    D=json.load(open(f'runs/ring{k}_compact.json'));out={}
    for T in D:
        base,limit,L,M,types,dist=behavior(T);p=T['p'];r=T['d']%p;bad=[]
        for n in range(T['d']+p,limit,p):
            if n<3*k-1:continue
            pts,failed=finite(T,n);
            if failed:bad.append(n)
        print('k',k,'r',r,'cut',limit,'failed',bad,flush=True);out[r]={'cut':limit,'bad':bad}
    Path(f'runs/wrap{k}_finite_status.json').write_text(json.dumps(out))

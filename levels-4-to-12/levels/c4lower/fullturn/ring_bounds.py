"""Finite exact bounds for wrapping a periodic parabola with one finite defect."""
from pathlib import Path
from itertools import accumulate
from math import isqrt
import json,sys

def upward_sqrt(v):return isqrt(v)+(isqrt(v)**2<v)

def compress(T):
    d=T['dlen'];p=T['p'];n=T['n']; es=T['edges'];row=[[]for _ in range(n)]
    for i,j,b in es:row[i].append(j-i)
    row=[sorted(z)for z in row];assert all(row[i]==row[d+(i-d)%p]for i in range(d,n))
    bi=T['bias'];off=min(bi)
    return dict(k=T['k'],p=p,d=d,g=T['gaps'],b=[z-off for z in bi],e=row[:d+p])

def expand(T,n):
    d=T['d'];p=T['p'];assert n>=d+p and (n-d)%p==0
    idx=[i if i<d else d+(i-d)%p for i in range(n)]
    g=[T['g'][j]for j in idx];b=[T['b'][j]for j in idx];e=[T['e'][j]for j in idx];x=list(accumulate(g,initial=0))[:-1];L=sum(g)
    def pos(i):q,j=divmod(i,n);return x[j]+q*L
    return x,b,e,L,pos

def behavior(T,n=None):
    k=T['k'];d=T['d'];p=T['p'];g=T['g'];b=T['b'];B=max(b)-min(b);S=upward_sqrt(B);m=d+3*p
    x,bb,es,L,pos=expand(T,m);Dmax=0
    for i,row in enumerate(es):
        for v in row:
            w=pos(i+v)-x[i];M=abs(bb[i]-bb[(i+v)%m]);W=3*((M+w-1)//w+S+1);Dmax=max(Dmax,W+w)
    P=sum(g[d:]);h=(2*Dmax+2*P+P-1)//P;N=d+h*p
    if n is not None:N=n
    x,bb,es,L,pos=expand(T,N);boundL=0;lo_determinant=None;junk=0;tr=[]
    seen=set()
    for i,row in enumerate(es):
        for v in row:
            j=i+v;w=pos(j)-x[i];M=abs(bb[i]-bb[j%N]);W=3*((M+w-1)//w+S+1);lo=i-1;hi=j+1
            while x[i]-pos(lo)<=W:lo-=1
            while pos(hi)-pos(j)<=W:hi+=1
            low=0
            for z in range(lo+1,hi):
                if z in (i,j):continue
                u=pos(z)-x[i];v=u-w;bi=bb[i];bj=bb[j%N];bz=bb[z%N];
                D=w*u*v+bi*v-bj*u+bz*w
                if D==0:raise ValueError(('collinear',i,j,z))
                low+=D<0
                if lo_determinant is None or abs(D)<lo_determinant:lo_determinant=abs(D)
                q=(w,u,bj-bi,bz-bi,bi)
                if q in seen:continue
                seen.add(q)
                # sinc expansion, using π²<10. Allow only a strictly
                # smaller possible winding error than the integer determinant.
                Bn=abs(w*u*v)*(w*w+u*u+v*v)+4*(abs(bi*v**3)+abs(bj*u**3)+abs(bz*w**3))
                boundL=max(boundL,isqrt((5*Bn)//(3*abs(D)))+1)
                tr.append((u,w,bi,bj,bz,D))
            if low!=k-1:raise ValueError(('wrong rank',i,j,low))
    extra=max(0,(boundL-L+P-1)//P);return N,N+extra*p,L,boundL,tr,Dmax

if __name__=='__main__':
 for k in map(int,sys.argv[1:]):
  store=[]
  for f in sorted(Path('runs').glob(f'ring{k}_r*.json'),key=lambda a:int(a.stem.split('r')[-1])):
   T=compress(json.loads(f.read_text())); n,lim,L,eps,types,D=behavior(T);S=sum(T['g'][T['d']:])/T['p']; print(k,n%T['p'],n,lim,'L0',L,'typed',len(types),'D',round(D/S,1),flush=True);store.append(T)
  Path(f'runs/ring{k}_compact.json').write_text(json.dumps(store,separators=(',',':'))+'\n')

"""Exact all-length counts on every consecutive truncation of an integer parabolic-periodic point set."""
import argparse,json,math
from pathlib import Path
import numpy as np
def rectangles(data):
 X,B,D,k=data['x'],data['offset'],data['period_x'],data['rank'];p=len(X);H=max(B)-min(B);R=[]
 def x(h):q,r=divmod(h,p);return X[r]+D*q
 for i in range(p):
  xi=x(i);yi=xi*xi+B[i];j=i+1
  while True:
   xj=x(j)
   if sum((x(h)-xi)*(xj-x(h))>H for h in range(i+1,j))>=k:break
   dx=xj-xi;dy=xj*xj+B[j%p]-yi;A=dx*D*D;inner=[];left=[];right=[];ties=[]
   for r,t in enumerate(X):
    b=2*dx*D*t-dy*D;c=dx*(t*t+B[r]-yi)-dy*(t-xi);disc=b*b-4*A*c
    if disc<0:continue
    v=math.isqrt(disc)
    if v*v==disc:
     for root in {-b-v,-b+v}:
      if root%(2*A)==0:ties.append(r+root//(2*A)*p)
    if not disc:continue
    lim=math.isqrt(disc-1);lo=-((lim+b)//(2*A));hi=(lim-b)//(2*A)
    if lo>hi:continue
    lmax=min(hi,(i-1-r)//p);rmin=max(lo,(j-r)//p+1)
    left.extend(i-(r+q*p) for q in range(max(lo,lmax-k+1),lmax+1))
    right.extend((r+q*p)-j for q in range(rmin,min(hi,rmin+k-1)+1))
    inner.extend(r+q*p for q in range(max(lo,(i-r)//p+1),min(hi,(j-1-r)//p)+1))
   if len(inner)<k and not any(i<h<j for h in ties):
    lbound=min((i-h-1 for h in ties if h<i),default=None);rbound=min((h-j-1 for h in ties if h>j),default=None)
    a=[0]+sorted(left)[:k];b=[0]+sorted(right)[:k]
    def segment(v,h,cap):
     if h>=len(v):return
     high=v[h+1]-1 if h+1<len(v)else None
     if cap is not None:high=cap if high is None else min(cap,high)
     return (v[h],high) if high is None or v[h]<=high else None
    for s in range(k-len(inner)):
     ll=segment(a,s,lbound);rr=segment(b,k-1-len(inner)-s,rbound)
     if ll is not None and rr is not None:R.append([i,j-i,*ll,*rr])
   j+=1
 return R
def setup(r,p):
 inf=10**11;n0=0
 for i,d,lo,hi,rlo,rhi in r:
  a=hi if hi is not None else lo;b=rhi if rhi is not None else rlo
  n0=max(n0,d+1+a+b+p)
 a=np.array([[i,d,lo,inf if hi is None else hi,rlo,inf if rh is None else rh]for i,d,lo,hi,rlo,rh in r],dtype=np.int64)
 return n0,a
def counts(a,n,p):
 i,d,lo,hi,rlo,rhi=a.T;tail=n-1-d;left=np.maximum(lo,tail-rhi);right=np.minimum(hi,tail-rlo);aa=left[:,None];bb=right[:,None];res=(i[:,None]-np.arange(p))%p
 return np.maximum(0,(bb-res)//p-((aa-1-res)//p)).sum(axis=0)
if __name__=='__main__':
 c=argparse.ArgumentParser();c.add_argument('witness');c.add_argument('out');c.add_argument('--test',type=int,default=5);o=c.parse_args();d=json.load(open(o.witness));p=len(d['x']);k=d['rank'];rr=rectangles(d);n0,a=setup(rr,p);gain=sum(h is None and rh is None for _,_,l,h,r,rh in rr)
 assert gain>=len(d['edges'])
 print('rectangles',len(rr),'candidate gain',gain,'uniform onset',n0,flush=True)
 C={}
 for n in range(k,n0+2*p):
  V=counts(a,n,p)
  if n>=n0+p:assert np.all(V-counts(a,n-p,p)==gain)
  C[n]=(int(V.max()),int(V.argmax()))
 onset=k
 for n in range(k,n0+p):
  if C[n+p][0]-C[n][0]!=gain:onset=n+1
 dis=[None]*p
 for n in range(onset,onset+p):dis[n%p]=gain*n//p-C[n][0]
 if o.test:
  import sys;sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'automaton'));from fast_geometry import levels
  rng=np.random.default_rng(715)
  for n in rng.integers(k,min(250,n0+p),o.test):
   V=counts(a,n,p);s=int(rng.integers(p));xs,dv=[],[]
   for t in range(s,s+n):
    q,i=divmod(t,p);x=d['x'][i]+q*d['period_x'];xs.append(x);dv.append(d['offset'][i])
   assert len(levels(xs,dv,k)[0])==V[s]
 print('eventual best onset',onset,'deficit range',min(dis),max(dis),flush=True)
 out={'rank':k,'period':p,'gain':gain,'first_length':k,'uniform_onset':n0,'best_onset':onset,'deficit':dis,'finite':{str(n):C[n]for n in range(k,onset+p)},'rectangle_count':len(rr)}
 Path(o.out).write_text(json.dumps(out,separators=(',',':'))+'\n')

"""Certify finite cap compatibility with shorter phase-24 tiles via two one-sided substitutions."""
from itertools import accumulate,product
from collections import defaultdict
from pathlib import Path
import sys,json,math,argparse
from compact_boundary_check import normalized,counts,outward,make,P,G,U
from compact_affine_options import make as affine
from fast_geometry import levels
from bisect import bisect_left,bisect_right
HERE=Path(__file__).resolve().parent

def certify(X,B,anchor,l,r,cut,E,S,W,raw,guard):
 D0=raw['native_width'];X,B,D=normalized(X,B,l,anchor,W['period_x'],W,D0);sc=D//D0;ds=D//W['period_x'];origin=W['offset'][S]*ds**2
 X=[u-X[cut]for u in X];B=[b-origin for b in B];V=raw['tiles'];pts=[[(x*sc,b*sc**2)for x,b in zip(v['x'],v['b'])]for v in V];width=[v['H']*sc for v in V];N=[len(q)for q in pts];L=list(zip(X[:cut],B[:cut]));R=list(zip(X[cut:],B[cut:]));first=V[0];assert S==24 and width[0]==D and pts[0][0]==(0,0)
 for g in range(P):
  j=(S+g)%P;xx=ds*(W['x'][j]-W['x'][S]+D//ds*((S+g)//P));assert (xx,ds**2*(W['offset'][j]-W['offset'][S]))==pts[0][g]
 def legal(a,b):return {a,b}!={1,2}
 def allowed(g):return [0]if g else list(range(3))
 def positive(t,m,dx,bmin,bo):return 2*t*dx>=m and (t*t+bmin-bo)*dx>m*t
 bmin=min(b for q in pts for _,b in q);bmax=max(b for q in pts for _,b in q);emin=min(B+[bmin]);side=[R,[(-x,b)for x,b in L[::-1]]];merged=[defaultdict(list),defaultdict(list)]
 tloc=[{a:pts[a]for a in range(3)},{a:[(width[a]-x,b)for x,b in pts[a][::-1]]for a in range(3)}]
 for i,j,bl in E:
  h=int(i>=cut);sgn=1-2*h;u=X[i]*sgn;bo=B[i];dx=X[j]-X[i];s=sgn*(dx*dx+B[j]-B[i]);d0=sum((k>=cut)!=bool(h)for k in bl);eq=int(i<cut<=j);before=allowed(guard[h]);otherguard=guard[1-h]
  if positive(-u,s,dx,emin,bo):
   if d0 or eq:return False
   continue
  def walk(a,at,rem,zero,depth):
   if depth>9:return False
   if positive(at-u,s,dx,emin,bo):return rem==zero==0
   c,e=counts(tloc[h][a],u-at,bo,dx,s);rem-=c;zero-=e
   if min(rem,zero)<0:return False
   nx=at+width[a]
   if a==0 or not otherguard:
    if counts(side[h],u-nx,bo,dx,s)!=(rem,zero):return False
   return all(walk(b,nx,rem,zero,depth+1)for b in range(3)if legal(a,b))
  for a in before:
   desired=d0
   if eq:
    xj,bj=pts[a][j-cut];dx=xj-u;s=dx*dx+bj-bo
    if dx<=0:return False
    neg,ties=counts(L,u,bo,dx,s)
    if ties!=1 or neg>9:return False
    desired=9-neg
   if not walk(a,0,desired,eq,0):return False
 # For a tile origin inspect replacement of the infinite native ray by each
 # actual finite cap. The two sides can be checked independently. A crossing
 # endpoint at the end must be the actual corresponding finite label.
 edges={};maxs=0
 for a,b in product(range(3),repeat=2):
  if not legal(a,b):continue
  h=N[a];ww=width[a];q=pts[a]+[(ww+x,o)for x,o in pts[b]];out=[]
  for i,j in V[a]['e']:
   x,bo=q[i];xx,bj=q[j];dx=xx-x;s=dx*dx+bj-bo;out.append((i,j,x,bo,xx,bj,dx,s));maxs=max(maxs,(abs(s)+dx-1)//dx)
  edges[a,b]=out
 for h in (0,1):
  # h=0 finite exterior on LEFT, h=1 finite exterior on RIGHT; positive
  # offsets in side_up extend outwards. Positive center coordinate t points inwards.
  ext=[(-x,b)for x,b in L]if h==0 else R
  ray=[(-x + k*D,b)for k in range(1,7)for x,b in pts[0]]if h==0 else [(x+k*D,b)for k in range(6)for x,b in pts[0]]
  assert min(x for x,_ in ray)>=0 and positive(5*D,maxs,1,bmin,bmax)
  def safe(t):return positive(t,maxs,1,bmin,bmax)and all(positive(t+x,maxs,1,b,bmax)for x,b in ext)
  cutoff=0
  while not safe(cutoff):cutoff+=max(1,D//8)
  def test(a,at,near):
   # h=0 successor choice free; h=1 successor (toward right exterior) fixed
   # by near, with fictitious native 0 extending beyond an outer right boundary.
   suc=[b for b in range(3)if legal(a,b)]if h==0 else [near if near>=0 else 0]
   for b in suc:
    for i,j,x,bo,xx,bj,dx,s in edges[a,b]:
     t=at+(x if h==0 else width[a]-x);sr=s if h else -s
     if h==1 and near<0 and j>=N[a] and (j-N[a]>=len(R)or R[j-N[a]]!=(xx-width[a],bj)):return False
     if t>=cutoff or positive(t,sr,dx,emin,bo):continue
     if counts(ext,-t,bo,dx,sr)!=counts(ray,-t,bo,dx,sr):return False
   nxt=at+width[a]
   if nxt>=cutoff:return True
   return all(test(b,nxt,a)for b in range(3)if legal(a,b))
  if not all(test(a,0,-1)for a in allowed(guard[h])):return False
 return True

def read_source(key,q,W):
 if key.startswith('affine'):
  r=int(key[6:]);X,B,_,_,l,rr,_,nphase,oldl=affine(r,0,1);return X,B,l,rr,(nphase+l-oldl)%97
 t=q['template'];X,B=make(t,q['n']);return X,B,len(t['gaps'][0]),q['n']-len(t['gaps'][2]),q['anchor']
def main():
 p=argparse.ArgumentParser();p.add_argument('out');p.add_argument('--verify',action='store_true');o=p.parse_args();W=json.load(open('r307_relative_witness.json'));raw=json.load(open('../c4lower/fullturn/full10_direct_tiles.json'));base=json.load(open('rank10_compact_bound.json'))['caps'];src=dict(affine35={},affine91={},**base);out={};S=24
 for key,q in src.items():
  X,B,l,r,anchor=read_source(key,q,W);n=len(X);E=levels(X,B,10)[0];cuts=sorted((i for i in range(l,r)if (anchor+i-l)%P==S),key=lambda z:abs(z-n/2));guards=[(0,0),(0,1),(1,0),(1,1)];best=None
  for g in guards:
   for cut in cuts:
    if certify(X,B,anchor,l,r,cut,E,S,W,raw,g):best=(cut,g);break
   if best:break
  if best:out[key]=dict(n=n,score=len(E),cut=best[0],guards=best[1]);print('successful',key,n,len(E),best,flush=True)
  else:print('incompatible',key,n,flush=True)
  dest=Path(o.out);dest.write_text(json.dumps(out,separators=(',',':'))+'\n')if not o.verify else None
 if o.verify:assert json.loads(json.dumps(out))==json.load(open(o.out))
if __name__=='__main__':main()

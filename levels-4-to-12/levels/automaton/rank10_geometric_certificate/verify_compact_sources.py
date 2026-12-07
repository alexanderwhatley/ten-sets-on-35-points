"""Recompute all level-ten incidences of the finite donors, every locally
possible concatenation, and every arithmetic progression in the certificate."""
import json,itertools,math
from pathlib import Path
from itertools import accumulate,chain,product
P=97
G=307
BONUS={5,6,12,18,30,35,42,48,60,72,90}
def upper(n):return G*n//P-20+int(n%P in BONUS)
def check(tiles,D):
 names=tuple(tiles);positions={};lefts=[];rights=[]
 for a,b in itertools.product(names,repeat=2):
  A,B=tiles[a],tiles[b];xs=A['x']+[A['period']+z for z in B['x']];bs=A['b']+B['b'];d=A['period']+B['period'];assert d>=2*D
  lefts.append([(x-d,y)for x,y in zip(xs,bs)if x-d>=-2*D]);rights.append([(x,y)for x,y in zip(xs,bs)if x<=2*D])
 def signs(points,u,bo,dx,rel):
  lo=eq=0
  for t,b in points:
   v=t-u
   if abs(v)>2*D:continue
   z=dx*(v*v+b-bo)-rel*v;lo+=z<0;eq+=z==0
  return lo,eq
 for name,S in tiles.items():
  X=S['x'];B=S['b'];d0=S['period'];h=len(X);middle=list(zip(X,B));rs=[[ (x+d0,b)for x,b in q]for q in rights]
  assert all(2*abs(b)<=D*D for b in B)
  for i,j,xj,bj in S['edge']:
   u=X[i];bo=B[i];dx=xj-u;rel=dx*dx+bj-bo
   if abs(rel)>dx*D:return False
   if j>=h:
    for v in tiles.values():
     if (v['x'][j-h]+d0,v['b'][j-h])!=(xj,bj):return False
   z=signs(middle,u,bo,dx,rel);L=set(signs(q,u,bo,dx,rel) for q in lefts);R=set(signs(q,u,bo,dx,rel)for q in rs)
   if len(L)>1 or len(R)>1:return False
   l=L.pop();r=R.pop()
   if (z[0]+l[0]+r[0],z[1]+l[1]+r[1])!=(9,2):return False
 return True
def rich_chords(x,b):
    n=len(x);y=[u*u+z for u,z in zip(x,b)]
    for i in range(n):
        for j in range(i+1,n):
            dx=x[j]-x[i];dy=y[j]-y[i];lo=[]
            for u in chain(range(i+1,j),range(i-1,-1,-1),range(j+1,n)):
                s=dx*(y[u]-y[i])-dy*(x[u]-x[i])
                if s==0:break
                if s<0:
                    if len(lo)==9:break
                    lo.append(u)
            else:
                if len(lo)==9:yield i,j,lo

def normalized(x,b,l,phase,Dnative,w,Dtiles):
 g=w['x'][(phase+1)%P]+Dnative*((phase+1)//P)-w['x'][phase];num=(x[l+1]-x[l])*Dnative;assert num%g==0;DC=num//g;D=math.lcm(DC,Dtiles);sc=D//DC;s0=D//Dnative
 xx=[sc*v for v in x];bb=[sc*sc*(v-b[l])+s0*s0*w['offset'][phase]for v in b];return xx,bb,D
def outward(t,dx,rel,D,H=None):
 # Worst vertical offset lies one squared native period below the origin.
 return 2*t*dx>=rel and (t*t-(D*D if H is None else H))*dx>rel*t
def counts(points,u,b,dx,rel):
 n=e=0
 for x,o in points:
  t=x-u;v=(t*t+o-b)*dx-rel*t;n+=v<0;e+=v==0
 return n,e
def to_left(C,span):return [(x-span,b)for x,b in C]
def add(X,Y,span):return X+[(span+x,b)for x,b in Y]
def checkcap(x,b,l,r,anchor,W,tile,TScale,S,edges,z):
 Dnative=W['period_x'];X,B,D=normalized(x,b,l,anchor,Dnative,W,TScale);tscale=D//TScale
 if (anchor+z-l)%P!=S:return False
 H=max(max(B),D*D//2+1)-min(min(B),-D*D//2-1)
 # Check the source's full claimed periodic core once, including the cap-adjacent end.
 for i in range(l,r):
  j=(anchor+i-l)%P
  if B[i]!=W['offset'][j]*(D//Dnative)**2:return False
  if i+1<r:
   g=W['x'][j+1]-W['x'][j]if j+1<P else Dnative+W['x'][0]-W['x'][j]
   if X[i+1]-X[i]!=g*(D//Dnative):return False
 cut=X[z];XL=[v-cut for v in X];L=list(zip(XL[:z],B[:z]));R=list(zip(XL[z:],B[z:]));typ=tuple(tile);tpts={a:[(h*tscale,o*tscale**2)for h,o in zip(q['x'],q['b'])]for a,q in tile.items()};sp={a:q['period']*tscale for a,q in tile.items()};right=[];left=[]
 for a,c in product(typ,repeat=2):
  Y=add(tpts[a],tpts[c],sp[a]);d=sp[a]+sp[c];right.append((Y,d));left.append((to_left(Y,d),d))
 for a in typ:
  right.append((add(tpts[a],R,sp[a]),None))
  left.append(([(u-sp[a],o)for u,o in L]+to_left(tpts[a],sp[a]),None))
 for i,j,below in edges:
  u=XL[i];bo=B[i];dx=XL[j]-u;rel=dx*dx+B[j]-bo
  if i<z:
   desired=(sum(k>=z for k in below),int(j>=z))
   if outward(-u,dx,rel,D,H):
    assert desired==(0,0)
    continue
   if j>=z and any(len(q)<=j-z or q[j-z]!=(XL[j],B[j])for q in tpts.values()):return False
   for sites,d in right:
    if d is not None and not outward(d-u,dx,rel,D,H):return False
    if counts(sites,u,bo,dx,rel)!=desired:return False
  else:
   desired=(sum(k<z for k in below),0)
   if outward(u,dx,-rel,D,H):
    assert desired==(0,0)
    continue
   for sites,d in left:
    if d is not None and not outward(d+u,dx,-rel,D,H):return False
    if counts(sites,u,bo,dx,rel)!=desired:return False
 # With at least two whole intervening tiles, bound each finite exterior site
 # individually using |m-2u| <= D and b_origin <= D^2/2 on every tile.
 # Its distance from the inner origin is at least |p|+2D. The parabola
 # v^2-Dv is increasing there, including for any larger tile context.
 if any(2*((abs(v)+2*D)**2-D*(abs(v)+2*D)+o)<=D*D for v,o in L+R):return False
 # Middle-row incidences with the one or two predecessor/successor tiles reaching a finite end.
 baseleft=to_left(add(tpts['0'],tpts['0'],sp['0']),2*sp['0']);baseright=add(tpts['0'],tpts['0'],sp['0'])
 lc=[L]+[[(u-sp[a],o)for u,o in L]+to_left(tpts[a],sp[a])for a in typ]
 rc=[R]+[add(tpts[a],R,sp[a])for a in typ]
 for name,q in tile.items():
  h=len(q['x']);span=sp[name]
  for i,j,xj,bj in q['edge']:
   u,bo=tpts[name][i];dx=tscale*xj-u;rel=dx*dx+tscale*tscale*bj-bo
   if j>=h and (len(R)<=j-h or R[j-h]!=(tscale*xj-span,tscale*tscale*bj)):return False
   if not outward(u,dx,-rel,D,H):
    want=counts(baseleft,u,bo,dx,rel)
    if any(counts(arr,u,bo,dx,rel)!=want for arr in lc):return False
   if not outward(span-u,dx,rel,D,H):
    want=counts(baseright,u-span,bo,dx,rel)
    if any(counts(arr,u-span,bo,dx,rel)!=want for arr in rc):return False
 return True
def classify(donors,tiles):
 candidates={}
 for r,(n,s) in donors.items():
  for a in range(P):
   for b in range(P):
    v=n+a*len(tiles['5']['x'])+b*len(tiles['7']['x']);h=s+a*len(tiles['5']['edge'])+b*len(tiles['7']['edge'])
    if h==upper(v)and(v%P not in candidates or v<candidates[v%P][0]):candidates[v%P]=(v,r,a,b,h)
 return candidates
def main():
 raw=json.loads((Path(__file__).resolve().parent/'compact_sources.json').read_text());W=raw['reference'];T=raw['blocks'];tiles=T['tiles'];assert check(tiles,T['D'])
 assert {s:(len(v['x']),len(v['edge']))for s,v in tiles.items()}=={'0':(97,307),'5':(164,519),'7':(152,481)}
 for t in tiles.values():
  assert t['x'][0]==0 and len(t['x'])==len(t['b']) and all(a<b for a,b in zip(t['x'],t['x'][1:]+[t['period']])) and t['period']>=T['D']
  assert len({(i,j)for i,j,x,b in t['edge']})==len(t['edge']);assert all(0<=i<len(t['x'])and i<j for i,j,_,_ in t['edge'])
  for i,j,x,b in t['edge']:
   if j<len(t['x']):assert (x,b)==(t['x'][j],t['b'][j])
 donors={}
 for tag,q in raw['sources'].items():
  X,B=q['x'],q['b'];assert len(X)==len(B)and all(a<b for a,b in zip(X,X[1:]));E=list(rich_chords(X,B));assert len(E)==q['score'],tag
  assert checkcap(X,B,q['left'],q['right'],q['anchor'],W,tiles,T['D'],T['phase'],E,q['cut']),tag
  donors[tag]=len(X),len(E);print('verified',tag,len(X),len(E),flush=True)
 plans=classify(donors,tiles);assert set(plans)==set(range(P))
 # For any source selected below the analytical upper's onset, add enough
 # ordinary reference periods to compare the upper formula at n>=201.
 starts=[n+P*max(0,(201-n+P-1)//P)for n,_,_,_,_ in plans.values()]
 cutoff=max(starts)-P+1;assert cutoff==raw['expected_cutoff']
 print('All 97 residues certified for every n >=',cutoff,'using',len(donors),'geometric donors')
if __name__=='__main__':main()

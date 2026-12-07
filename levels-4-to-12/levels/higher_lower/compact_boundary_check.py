"""Integer certification of finite caps compatible with every compact defect-word concatenation."""
import argparse,json,math,sys
from pathlib import Path
from itertools import accumulate,product
from collections import Counter
from rank10_graft_check import P,G,K,U,direction
from compact_defect_tiles import check
from cap_extension import compact,make,enumerate_edges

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
def analyze(n,s,t,phase,W,T,D,S,scan):
 l=len(t['gaps'][0]);r=n-len(t['gaps'][2]);x,b=make(t,n);E=scan(x,b,K)
 if len(E)<s:return None
 cuts=sorted([z for z in range(l,r)if (phase+z-l)%P==S],key=lambda z:abs(z-(n-1)/2))
 for z in cuts:
  if checkcap(x,b,l,r,phase,W,T,D,S,E,z):return dict(n=n,score=len(E),cut=z,anchor=phase,template=t)
 return None
def assemble(out):
 sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'automaton'));from fast_geometry import levels
 scan=lambda x,b,k:levels(x,b,k)[0];native=json.load(open('r307_relative_witness.json'));block=json.load(open('rank10_compact_tiles.json'));S=block['phase'];T=block['tiles'];D=block['D'];assert check(T,D);small={};donors=list(Path('caps').glob('k10n*.json'))+list(Path('../automaton/rank10_boundaries').glob('cap_r*.json'));cache=Path('compact_native_sources');cache.mkdir(exist_ok=True)
 for pth in donors:
  a=json.load(open(pth));n=a['n'];r=n%P;d=direction(a,native)
  if d is None:continue
  if d[0]<0:
   a=dict(a,gaps=a['gaps'][::-1],offsets=a['offsets'][::-1],left=n-a['right'],right=n-a['left']);d=direction(a,native)
  assert d and d[0]==1
  l=a['left'];t=compact(a);Q=P*a['score']-G*n;record=cache/f'{pth.parent.name}_{pth.stem}.json';qq=[]
  if record.exists():
   v=json.load(open(record))
   if v['rawscore']==a['score'] and v['Q']==Q:qq=v['records']
  if not qq:
   for N in range(n%P if n%P else P,n+3*P+1,P):
    if N<max(60,len(t['gaps'][0])+len(t['gaps'][2])+3):continue
    target=U(N)-4 if N>=201 else -1;q=analyze(N,target,t,d[1],native,T,D,S,scan)
    if q:
     if not qq or P*q['score']-G*q['n']>P*qq[-1]['score']-G*qq[-1]['n']:qq.append(q)
     if P*q['score']-G*q['n']>=Q:break
   record.write_text(json.dumps(dict(rawscore=a['score'],Q=Q,records=qq),separators=(',',':'))+'\n')
  for q in qq:
   tag=pth.parent.name+'/'+pth.name+'@'+str(q['n']);small[tag]=q
  if len(small)%15==0:print('base boundaries',len(small),flush=True)
 best={};early_best={};pairs=[(i,j)for i in range(31)for j in range(31)]
 for tag,q in small.items():
  for i,j in pairs:
   n=q['n']+164*i+152*j;v=q['score']+519*i+481*j;r=n%P;gap=(G*n//P-20+int(r in {5,6,12,18,30,35,42,48,60,72,90}))-v
   key=(-gap,-n)
   if r not in best or key>best[r][0]:best[r]=(key,dict(cap=tag,counts=[i,j],start=n,score=v,gap=gap))
   if gap<=1 and (r not in early_best or n<early_best[r]['start']):early_best[r]=dict(cap=tag,counts=[i,j],start=n,score=v,gap=gap)
 refs={v['cap']for k,v in best.values()}|{v['cap']for v in early_best.values()};db=dict(native=native,block=block,caps={k:small[k]for k in refs},classes={str(k):v for k,(_,v)in best.items()},early={str(k):v for k,v in early_best.items()});out.write_text(json.dumps(db,separators=(',',':'))+'\n');validate(db,True)
def validate(db,fast):
 scan=enumerate_edges
 if fast:
  sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'automaton'));from fast_geometry import levels
  scan=lambda x,b,k:levels(x,b,k)[0]
 A=db['block'];T=A['tiles'];W=db['native'];assert check(T,A['D'])
 for s,q in db['caps'].items():
  t=q['template'];n=q['n'];X,B=make(t,n);E=scan(X,B,K);assert len(E)==q['score'];assert checkcap(X,B,len(t['gaps'][0]),n-len(t['gaps'][2]),q['anchor'],W,T,A['D'],A['phase'],E,q['cut'])
 for typ in ('classes','early'):
  ix=db[typ];assert len(ix)==P;gg=[];st=[]
  for r,h in ix.items():
   q=db['caps'][h['cap']];a,b=h['counts'];n=q['n']+a*164+b*152;v=q['score']+a*519+b*481;assert n==h['start'] and n%P==int(r)
   n1=n+P*max(0,(201-n+P-1)//P);v1=v+G*((n1-n)//P);assert U(n1)-v1==h['gap'];gg.append(h['gap']);st.append(n1)
  assert max(gg)<=1;print(typ,'U−1 onset',max(st)-P+1,'exact',gg.count(0),'residues',flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('file',type=Path);p.add_argument('--assemble',action='store_true');p.add_argument('--fast',action='store_true');o=p.parse_args();assemble(o.file)if o.assemble else validate(json.load(open(o.file)),o.fast)

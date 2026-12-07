"""Test every two-neighbor context of the unpadded interchangeable ordinary blocks."""
import argparse,json,sys,itertools
from pathlib import Path
from itertools import accumulate
from rank10_graft_check import P,G,K,periodic_rows,U
def gettiles(w,ds,phase):
 sc=1000;D=w['period_x']*sc;data=[('0',w,phase,P,sc)]
 for k,f in ds.items():data.append((str(k),f,(phase-f['native_phase'])%P,P+f['defect_length'],sc//f['native_scale']))
 out={}
 for name,f,t,h,c in data:
  p=len(f['x']);gs=[v-u for u,v in zip(f['x'],f['x'][1:]+[f['period_x']])];rr=periodic_rows(f);ix=[(t+i)%p for i in range(h)];g=[c*gs[i]for i in ix];b=[c*c*f['offset'][i]for i in ix];x=list(accumulate(g[:-1],initial=0));edge=[]
  def pt(i):
   q,j=divmod(t+i,p);return c*(q*f['period_x']+f['x'][j]-f['x'][t]),c*c*f['offset'][j]
  for i,j in enumerate(ix):
   for d in rr[j]:
    xx,bb=pt(i+d);edge.append([i,i+d,xx,bb])
  assert G*h-97*len(edge)==int(name),(phase,name,h,len(edge))
  out[name]=dict(x=x,b=b,period=sum(g),edge=edge)
 return D,out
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
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,default=Path('rank10_compact_tiles.json'));ap.add_argument('--phases',nargs='*',type=int);o=ap.parse_args();w=json.load(open('r307_relative_witness.json'));ds={i:json.load(open(f))for i,f in [(5,'near_defect_67_6_w6.json'),(7,'near_defect_55_0_w6.json')]};ps=o.phases or sorted(range(P),key=lambda t:abs(t-41))
 for c in ps:
  try:D,T=gettiles(w,ds,c)
  except AssertionError:continue
  if check(T,D):
   print('EXACT COMPACT CONCATENATION',c,'tiles',[(k,len(v['x']),len(v['edge']))for k,v in T.items()],flush=True);o.output.write_text(json.dumps(dict(phase=c,D=D,tiles=T),separators=(',',':'))+'\n');break
  print('no',c,flush=True)

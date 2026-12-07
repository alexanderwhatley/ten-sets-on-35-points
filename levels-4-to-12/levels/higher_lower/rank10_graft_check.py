"""Verify native-chart splice families with two periods of agreement around every seam."""
import argparse,json,sys
from collections import Counter
from fractions import Fraction as F
from itertools import accumulate
from pathlib import Path
from cap_extension import compact,make,enumerate_edges
from verify_periodic_quadratics import verify
P=97;G=307;K=10;BONUS={5,6,12,18,30,35,42,48,60,72,90}
def U(n):return G*n//P-20+int(n%P in BONUS)
def periodic_rows(a):
 size=len(a['x']);out=[[]for _ in range(size)]
 for i,j in a['edges']:assert 0<=i<size and j>i;out[i].append(j-i)
 return out
def tile_from_defect(a,w,pad=2):
 p=P;t=(p-a['native_phase'])%p;N=len(a['x']);sc=a['native_scale'];D=w['period_x']*sc
 g=[v-u for u,v in zip(a['x'],a['x'][1:]+[a['period_x']])];b=a['offset'];rows=periodic_rows(a)
 wg=[sc*(v-u)for u,v in zip(w['x'],w['x'][1:]+[w['period_x']])];wb=[sc*sc*v for v in w['offset']];wr=periodic_rows(w)
 gg=wg*pad+g[t:]+g[:t]+wg*pad;bb=wb*pad+b[t:]+b[:t]+wb*pad;rr=wr*pad+rows[t:]+rows[:t]+wr*pad
 return dict(rank=K,period_x=sum(gg),x=list(accumulate(gg[:-1],initial=0)),offset=bb,edges=[[i,i+d]for i,ds in enumerate(rr)for d in ds],native_scale=sc)
def tile_check(tile,w):
 sc=tile.get('native_scale',1);D=w['period_x']*sc;p=len(tile['x']);g=[v-u for u,v in zip(tile['x'],tile['x'][1:]+[tile['period_x']])];wg=[sc*(v-u)for u,v in zip(w['x'],w['x'][1:]+[w['period_x']])];wb=[sc*sc*z for z in w['offset']]
 assert p>=4*P and g[:2*P]==g[-2*P:]==wg*2 and tile['offset'][:2*P]==tile['offset'][-2*P:]==wb*2
 assert max(2*abs(v)for v in tile['offset'])<=D*D
 for i,j in tile['edges']:
  q,r=divmod(j,p);delta=tile['x'][r]+q*tile['period_x']-tile['x'][i];raw=delta*delta+tile['offset'][r]-tile['offset'][i];assert abs(raw)<=D*delta
 verify(tile)
def direction(t,w):
 l=t['left'];G0=t['gaps'][l:l+P];B0=t['offsets'][l:l+P];D=sum(G0);dw=w['period_x'];g=[v-u for u,v in zip(w['x'],w['x'][1:]+[dw])];b=w['offset']
 for s in (1,-1):
  for j in range(P):
   if all(G0[h]*dw==g[(j+s*h-(s<0))%P]*D and (B0[h]-B0[0])*dw**2==(b[(j+s*h)%P]-b[j])*D**2 for h in range(P)):return s,j
 return None
def cap_check(x,b,l,r,z,w,edges):
 n=len(x);D=(x[l+P]-x[l]);dw=w['period_x'];j=next((h for h in range(P)if all((x[i+1]-x[i])*dw==(w['x'][(h+i-l+1)%P]+dw*((h+i-l+1)//P)-w['x'][(h+i-l)%P]-dw*((h+i-l)//P))*D and (b[i]-b[l])*dw**2==(w['offset'][(h+i-l)%P]-w['offset'][h])*D**2 for i in range(l,r-1))),None)
 if j is None:return False
 if (j+z-l)%P or min(x[z]-x[l],x[r-1]-x[z])<2*D:return False
 for v in b:
  if 2*abs((v-b[l])*dw**2+w['offset'][j]*D**2)>D**2*dw**2:return False
 # Points within 2 original periods past the split coincide. Beyond that range,
 # check both the sign and monotonicity of the worst admissible signed height.
 for i,h,_ in edges:
  dx=x[h]-x[i];d=dx*dx+b[h]-b[i];gap=x[z]-x[i]+2*D if i<z else x[i]-x[z]+2*D;rel=d if i<z else -d
  if 2*gap*dx<=rel or (gap*gap-D*D)*dx<=rel*gap:return False
 return True
def verify_all(db,fast=False):
 w=db['native'];assert verify(w)==G
 if fast:
  sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'automaton'));from fast_geometry import levels
  scan=lambda x,b,k:levels(x,b,k)[0]
 else:scan=enumerate_edges
 for t in db['tiles'].values():tile_check(t,w)
 for name,t in db['caps'].items():
  x,b=make(t['template'],t['n']);edges=scan(x,b,K);assert len(edges)==t['score'];assert cap_check(x,b,len(t['template']['gaps'][0]),t['n']-len(t['template']['gaps'][2]),t['cut'],w,edges)
 gaps=[];starts=[];hist={}
 for rr,p in db['classes'].items():
  r=int(rr);s=db['caps'][p['cap']];n=s['n'];v=s['score']
  for tag,a in p['multiplicity'].items():
   t=db['tiles'][tag];n+=len(t['x'])*a;v+=len(t['edges'])*a
  assert n==p['start'] and n%P==r and v==p['score'] and p['gap']==U(n)-v;assert n>=201;gaps.append(U(n)-v);starts.append(n)
 assert len(gaps)==P and max(gaps)<=1
 print('verified all 97 residue classes, exact in',gaps.count(0),'maximum gap',max(gaps),'uniform onset',max(n-P+1 for n in starts),'largest induction base',max(starts),flush=True)
def assemble(out):
 sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'automaton'));from fast_geometry import levels
 w=json.load(open('r307_relative_witness.json'));tiles={}
 for d,f in [(5,'near_defect_67_6_w6.json'),(7,'near_defect_55_0_w6.json')]:
  v=json.load(open(f));t=tile_from_defect(v,w,2);assert G*len(t['x'])-P*len(t['edges'])==d;tile_check(t,w);tiles[str(d)]=t;print('verified ordinary defect',d,len(t['x']),len(t['edges']),flush=True)
 candidates={};pool=list(Path('caps').glob('k10n*.json'))+list(Path('../automaton/rank10_boundaries').glob('cap_r*.json'))
 for path in pool:
  q=json.load(open(path));n=q['n'];s=direction(q,w)
  if s is None:continue
  if s[0]<0:
   q=dict(q,gaps=q['gaps'][::-1],offsets=q['offsets'][::-1],left=n-q['right'],right=n-q['left']);s=direction(q,w);assert s and s[0]>0
  t=compact(q);l=q['left'];r0=q['right'];e0=q['score'];name=path.parent.name+'/'+path.name
  for v in range(1,7):
   N=n+v*P;x,b=make(t,N);r=r0+v*P;D=x[l+P]-x[l];sites=[z for z in range(l,r)if not(s[1]+z-l)%P and min(x[z]-x[l],x[r-1]-x[z])>=2*D]
   if not sites:continue
   E=levels(x,b,K)[0]
   if len(E)<e0+v*G:continue
   cut=next((z for z in sites if cap_check(x,b,l,r,z,w,E)),None)
   if cut is None:continue
   old=candidates.get(n%P);rec=dict(template=t,n=N,score=len(E),cut=cut,drawing=name);Q=P*len(E)-G*N
   if old is None or (Q,-N)>(P*old['score']-G*old['n'],-old['n']):candidates[n%P]=rec
   break
  if len(candidates)%12==0:print('compatible caps',len(candidates),flush=True)
 best={};used={}
 for base,s in candidates.items():
  for a in range(P):
   for b in range(P):
    h=s['n']+a*len(tiles['5']['x'])+b*len(tiles['7']['x']);v=s['score']+a*len(tiles['5']['edges'])+b*len(tiles['7']['edges']);r=h%P;gap=U(h)-v
    quality=(-gap,-h)
    if r not in best or quality>best[r][0]:best[r]=(quality,dict(cap=str(base),multiplicity={'5':a,'7':b},start=h,score=v,gap=gap))
 cls={str(i):best[i][1]for i in sorted(best)};used={str(k):v for k,v in candidates.items()if any(t['cap']==str(k)for t in cls.values())};data=dict(native=w,tiles=tiles,caps=used,classes=cls);out.write_text(json.dumps(data,separators=(',',':'))+'\n');verify_all(data,True)
if __name__=='__main__':
 c=argparse.ArgumentParser();c.add_argument('file',type=Path);c.add_argument('--assemble',action='store_true');c.add_argument('--fast',action='store_true');o=c.parse_args()
 if o.assemble:assemble(o.file)
 else:verify_all(json.loads(o.file.read_text()),o.fast)

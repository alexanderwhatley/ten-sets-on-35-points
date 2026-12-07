"""Check shortest graft donors directly against all compact finite-boundary contexts."""
import argparse,json,math,sys
from pathlib import Path
from itertools import accumulate
from compact_boundary_check import checkcap,P,G,U
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE.parent/'automaton'));sys.path.insert(0,str(HERE.parent/'automaton'/'rank10_geometry'))
from verify_finite_affine_grafts import make
from fast_geometry import levels

def get(r,pad,halo,T,W):
 X,B,orig,cut,l,rr,D,nphase,oldl=make(r,pad,halo);n=len(X);E=levels(X,B,10)[0];v=len(E)
 if v<U(n):return None
 S=T['phase'];Dt=T['D'];q=T['tiles'];ph=(S-(cut-l))%97
 if l+1>=rr:return None
 cuts=[z for z in range(l,rr)if (ph+z-l)%P==S];cuts.sort(key=lambda z:abs(z-n/2))
 for z in cuts:
  if checkcap(X,B,l,rr,ph,W,q,Dt,S,E,z):
   print('AFFINE',r,n,v,'pad halo',pad,halo,'cut',z,'core',l,rr,flush=True)
   return dict(n=n,score=v,cut=z,pad=pad,halo=halo,origin=r,anchor=ph)
 return None
def main():
 p=argparse.ArgumentParser();p.add_argument('out');p.add_argument('--verify',action='store_true');o=p.parse_args();T=json.load(open('rank10_compact_tiles.json'));W=json.load(open('r307_relative_witness.json'))
 if o.verify:
  db=json.load(open(o.out))
  for r,a in db['affine'].items():assert get(int(r),a['pad'],a['halo'],T,W)==a
 else:
  affine={};options=sorted([(a,b)for a in range(4)for b in range(5)],key=lambda q:sum(q))
  for r in (35,91):
   for pad,halo in options:
    try:d=get(r,pad,halo,T,W)
    except AssertionError:continue
    if d and(r not in affine or d['n']<affine[r]['n']):affine[r]=d
    if r in affine and (affine[r]['n']==(423 if r==35 else 382) or pad+halo>=4):break
  assert len(affine)==2;db=dict(affine=affine)
 sources={}
 regular=json.load(open('rank10_compact_bound.json'))['caps'];sources.update({k:(a['n'],a['score'])for k,a in regular.items()})
 for k,a in db['affine'].items():sources['affine'+str(k)]=a['n'],a['score']
 result={}
 for key,(n,v)in sources.items():
  for a in range(50):
   for b in range(50):
    z=n+164*a+152*b;h=v+519*a+481*b;r=z%P
    c=max(0,(201-z+P-1)//P);z+=P*c;h+=G*c
    if h!=U(z):continue
    if r not in result or z<result[r][0]:result[r]=[z,key,a,b,h]
 assert len(result)==97;onset=max(a[0]for a in result.values())-96
 if o.verify:
  # Stored early seeds can precede the range n>=201 of the upper formula.
  # Compare at the first translate in that range, exactly as in the search.
  reference={}
  for residue,entry in db['classes'].items():
   n,key,a,b,score=entry
   base_n,base_score=sources[key]
   extra=n-(base_n+164*a+152*b)
   assert extra>=0 and extra%P==0
   assert score==base_score+519*a+481*b+G*(extra//P)
   shifts=max(0,(201-n+P-1)//P)
   reference[residue]=[n+P*shifts,key,a,b,score+G*shifts]
  assert {str(r):a for r,a in result.items()}==reference and onset==db['onset']
 else:db['classes']=result;db['onset']=onset;Path(o.out).write_text(json.dumps(db,separators=(',',':'))+'\n')
 print('EXACT U for all n >=',onset,'largest base',max(result.values()),flush=True)
if __name__=='__main__':main()

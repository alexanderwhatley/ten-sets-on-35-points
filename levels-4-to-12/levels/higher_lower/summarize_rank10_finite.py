"""Combine verified cap tilings and finite integer drawings into all-size lower brackets."""
import argparse,json,sys
from pathlib import Path
from collections import Counter
from itertools import accumulate
from rank10_graft_check import P,G,U
from cap_extension import enumerate_edges
def combine(base,compact,drawings,cutoff):
 early=base['early_upper'];upper=lambda n:early.get(str(n),U(n));low=[-10**9]*(cutoff+1)
 for n in range(10,cutoff+1):
  if str(n)in base['finite']:low[n]=base['finite'][str(n)][1]
  else:
   s,i,v,_=base['infinite'][str(n%P)];assert n>=s;low[n]=v+G*((n-s)//P)
 # Each compact base cap can take an arbitrary word in the three certified ordinary blocks.
 core=[-10**9]*(cutoff+1)
 for a in compact['caps'].values():
  if a['n']<=cutoff:core[a['n']]=max(core[a['n']],a['score'])
 for n in range(10,cutoff+1):
  for size,val in ((97,307),(164,519),(152,481)):
   if n>=size:core[n]=max(core[n],core[n-size]+val)
  low[n]=max(low[n],core[n])
 for s,q in drawings.items():low[int(s)]=max(low[int(s)],q['score'])
 return {str(n):upper(n)-low[n] for n in range(10,cutoff+1)}
def verify(q,fast=False,parents=True):
 if fast:
  sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'automaton'));from fast_geometry import levels
  scan=lambda x,b,k:levels(x,b,k)[0]
 else:scan=enumerate_edges
 base=json.load(open(q['base']));compact=json.load(open(q['compact']))
 if parents:
  from rank10_uniform_check import verify as vu
  from compact_boundary_check import validate
  vu(base,fast);validate(compact,fast)
 for n,r in q['extra'].items():
  X=list(accumulate(r['gaps'],initial=0));B=r['offsets'];assert len(X)==len(B)==int(n)and len(scan(X,B,10))==r['score']
 d=combine(base,compact,q['extra'],q['cutoff']);assert d==q['gap']and min(d.values())>=0;assert q['cutoff']>=max(a['start']for a in compact['early'].values())-97
 print('ALL SIZES upper minus lower <=',max(d.values()),'through',q['cutoff'],'then <=1; verified cumulative-width cutoffs',[(w,max([int(n)for n,v in d.items()if v>w],default=9)+1)for w in range(1,max(d.values())+1)],flush=True)
def main():
 ap=argparse.ArgumentParser();ap.add_argument('out');ap.add_argument('--assemble',action='store_true');ap.add_argument('--fast',action='store_true');ap.add_argument('--skip-parent',action='store_true');o=ap.parse_args()
 if o.assemble:
  b='rank10_uniform_lower_next.json';c='rank10_compact_bound.json';bb=json.load(open(b));cc=json.load(open(c));N=max(v['start']for v in cc['early'].values())-P+1;gap=combine(bb,cc,{},N);ex={};cand=list(Path('finite_floor').glob('*.json'))+list(Path('finite').glob('k10n*.json'))
  for ff in cand:
   a=json.load(open(ff));n=a['n']
   if n>N:continue
   u=bb['early_upper'].get(str(n),U(n))
   if a['score']<=u-gap[str(n)]:continue
   if str(n)not in ex or a['score']>ex[str(n)]['score']:ex[str(n)]={k:a[k]for k in ['score','gaps','offsets']}
  obj=dict(base=b,compact=c,cutoff=N,extra=ex,gap=combine(bb,cc,ex,N));Path(o.out).write_text(json.dumps(obj,separators=(',',':'))+'\n')
 else:obj=json.load(open(o.out))
 verify(obj,o.fast,not o.skip_parent)
if __name__=='__main__':main()

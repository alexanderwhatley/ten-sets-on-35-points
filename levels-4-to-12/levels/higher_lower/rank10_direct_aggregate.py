"""Derive all-size rigorous brackets from certified finite and naturally concatenable point sets."""
import argparse,json,sys
from pathlib import Path
from rank10_graft_check import U,P,G
from summarize_rank10_finite import combine

def aggregate(fixed_drawings=None):
 base=json.load(open('rank10_uniform_lower_next.json')); compact=json.load(open('rank10_compact_bound.json')); affine=json.load(open('rank10_short_exact.json')); direct=json.load(open('rank10_direct_cap_sources_movable.json')); caprows=dict(compact['caps']);caprows.update({'affine'+k:v for k,v in affine['affine'].items()});draw={};stop=max(int(q[0])for q in affine['classes'].values());early=base['early_upper'];upper=lambda n:early.get(str(n),U(n)); bg=combine(base,{'caps':caprows},draw,stop)
 if fixed_drawings is not None:draw=fixed_drawings
 for d in (() if fixed_drawings is not None else (Path('finite'),Path('finite_floor'))):
  for ff in d.glob('k10n*.json'if d.name=='finite'else '*.json'):
   a=json.load(open(ff));n=a['n'];u=upper(n)
   if n>stop or a['score']<=u-bg[str(n)]or (str(n)in draw and draw[str(n)]['score']>=a['score']):continue
   draw[str(n)]={key:a[key]for key in ('gaps','offsets','score')}
 dr=combine(base,{'caps':caprows},draw,stop);gaps=list(dr.values());best={};init={}
 for r,v in affine['classes'].items():best[int(r)]=v
 for name,d in direct.items():
  for a in range(31):
   for b in range(31):
    c=(int(a>0 and b>0)+sum(d['guards']))if a+b>0 else 0;n=d['n']+67*a+55*b+97*c;e=d['score']+212*a+174*b+307*c;r=n%P
    if n<=stop and (n not in init or init[n][0]<e):init[n]=(e,name,a,b,c)
    v=max(0,(201-n+P-1)//P);n+=P*v;e+=G*v
    if e==U(n)and n<best[r][0]:best[r]=[n,name,a,b,c+v,e]
 for n in range(10,stop+1):
  if n-97 in init and(n not in init or init[n-97][0]+307>init[n][0]):
   e,name,a,b,c=init[n-97];init[n]=(e+307,name,a,b,c+1)
  if n in init:gaps[n-10]=min(gaps[n-10],upper(n)-init[n][0]);assert gaps[n-10]>=0
 largest=max(v[0]for v in best.values());onset=largest-96;assert max(gaps[onset-10:])==0
 widths={w:max((n for n,d in enumerate(gaps,start=10)if d>w),default=9)+1 for w in range(max(gaps)+1)}
 print('Complete U−S enclosures:',widths,'largest earliest purely parametric source',largest,'cutoff',onset,'finite width5 list',[i for i,z in enumerate(gaps,start=10)if z==5],flush=True)
 return dict(onset=onset,classes=best,drawings=draw,checked_until=stop,width=widths,gaps=gaps)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('out');p.add_argument('--verify',action='store_true');o=p.parse_args();ff=Path(o.out);q=aggregate(json.loads(ff.read_text())['drawings'] if o.verify else None);data=json.loads(json.dumps(q))
 if o.verify:
  from cap_extension import enumerate_edges
  from itertools import accumulate
  assert data==json.load(open(ff))
  for n,r in data['drawings'].items():assert len(enumerate_edges(list(accumulate(r['gaps'],initial=0)),r['offsets'],10))==r['score']
 else:ff.write_text(json.dumps(data,separators=(',',':'))+'\n')

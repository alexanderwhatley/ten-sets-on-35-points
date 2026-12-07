"""Assemble or verify finite additive certificates at every integer size for straight rank ten."""
import argparse,hashlib,json,math,sys
from collections import Counter
from itertools import accumulate
from pathlib import Path
from cap_extension import compact,extension,make,enumerate_edges
here=Path(__file__).resolve().parent
P=97;G=307;K=10
BONUS={5,6,12,18,30,35,42,48,60,72,90}
def upper(n,early):return early.get(str(n),G*n//P-20+int(n%P in BONUS))
def canonical(d):return json.dumps(d,separators=(',',':'),sort_keys=True)
def verify(d,fast=False):
 if fast:
  sys.path.insert(0,str(here.parent/'automaton'));from fast_geometry import levels
  scan=lambda x,b,k:levels(x,b,k)[0]
 else:scan=enumerate_edges
 early=d['early_upper'];temps=d['templates']
 def run(i,n):t=temps[str(i)];x,b=make(t,n);return scan(x,b,K)
 errs=[];cap_gaps=[]
 for r in range(P):
  n,i,s,cut=d['infinite'][str(r)];assert n%P==r and n>=201
  edges=run(i,n);assert len(edges)>=s
  assert extension(temps[str(i)],n,edges,G)is not None
  gap=upper(n,early)-s;assert gap>=0;errs.append(gap);cap_gaps.append(gap)
  for m in range(K+(r-K)%P,n,P):
   rec=d['finite'][str(m)];t,val=rec
   if isinstance(t,int):a=run(t,m)
   else:
    x=list(accumulate(t['gaps'],initial=0));a=scan(x,t['offsets'],K)
   assert len(a)>=val;gap=upper(m,early)-val;assert gap>=0;errs.append(gap)
 assert max(errs)==d['uniform_gap'];print('All-size maximum upper minus checked lower',max(errs),'eventual maximum',max(cap_gaps),'exact large residues',cap_gaps.count(0),'finite records',len(d['finite']),'cap families',len(temps),flush=True)
def assemble(out):
 sys.path.insert(0,str(here.parent/'automaton'));from fast_geometry import levels
 pfile=Path('rank10_finite_prefix.json');early0=json.load(open(pfile))['cases'];early={z:v['straight_upper']for z,v in early0.items()if int(z)<20}
 for line in Path('../automaton/finite10_short_final.log').read_text().splitlines():
  q=line.split()
  if len(q)==2 and all(v.isdigit()for v in q)and int(q[0])<=330:early[q[0]]=int(q[1])
 assert len(early)>=321
 for n in range(201,331):assert early[str(n)]==G*n//P-20+int(n%P in BONUS)
 early={k:v for k,v in early.items()if int(k)<=200}
 by={r:[]for r in range(P)};templates=[];seen={}
 def add(t,n,val):
  key=canonical(t)
  if key not in seen:seen[key]=len(templates);templates.append(t)
  ix=seen[key];ls=by[n%P]
  if not any(v[0]==ix for v in ls):ls.append((ix,n,val))
 for globpat in ('caps/k10n*.json','trimcaps/k10n*_R18.json','../automaton/rank10_boundaries/cap_r*.json','bankcaps/r*.json'):
  for f in Path('.').glob(globpat):
   try:
    z=json.loads(f.read_text());n=z['n'];t=z.get('template')or compact(z);val=z.get('value',z.get('score'));add(t,n,val)
   except (KeyError,ValueError,AssertionError) as e:print('skip',f,e)
 for ff in (Path('../automaton/rank10_transport/transported.json'), Path('../automaton/rank10_geometry/rank10_templates.json')):
  if ff.exists():
   table=json.load(open(ff));table=table.get('templates',table)
   for rec in table.values():
    if all(k in rec for k in ('gaps','offsets','start','score','period')):add(dict(gaps=rec['gaps'],offsets=rec['offsets'],period=rec['period']),rec['start'],rec['score'])
 w=json.load(open('r307_relative_witness.json'));g=[v-u for u,v in zip(w['x'],w['x'][1:]+[w['period_x']])];b=w['offset'];d=json.load(open('rank10_truncation_profile.json'))
 from truncation_partition import setup,counts,rectangles
 _,rect=setup(rectangles(w),P)
 for r in range(P):
  n=4*P+r;vals=counts(rect,n,P);s=int(vals.argmax());t=dict(period=P,gaps=[[],g[s:]+g[:s],[]],offsets=[[],b[s:]+b[:s],[]]);add(t,n,int(vals[s]))
 finite={};chosen={};use=set();maxerr=0
 for r,q in by.items():
  q.sort(key=lambda row:-(P*row[2]-G*row[1]));best=None
  for ix,n,s in q:
   if best is not None and P*s-G*n<best[0]:break
   t=templates[ix];lo=len(t['gaps'][0])+len(t['gaps'][2])
   for z in range(n,max(200,lo),-P):
    x,b=make(t,z);es=levels(x,b,K)[0];u=len(es);cut=extension(t,z,es,G)
    if cut is None:continue
    if u>upper(z,early):raise ValueError(('invalid upper',z,u,upper(z,early)))
    if best is None or (P*u-G*z,-z)>(best[0],-best[1]):best=(P*u-G*z,z,ix,u,cut)
  assert best is not None,r
  quality,n,i,s,cut=best;chosen[r]=[n,i,s,cut];use.add(i);maxerr=max(maxerr,upper(n,early)-s)
  for z in range(K+(r-K)%P,n,P):
   ub=upper(z,early);record=None
   for path in Path('finite').glob(f'k10n{z}_*.json'):
    dat=json.load(open(path));x=list(accumulate(dat['gaps'],initial=0));val=len(levels(x,dat['offsets'],K)[0])
    if val>ub:raise ValueError(('invalid finite upper',z,val,ub))
    if record is None or val>record[1]:record=[dict(gaps=dat['gaps'],offsets=dat['offsets']),val]
    if val==ub:break
   for ix,n0,v in q:
    if record is not None and record[1]==ub:break
    t=templates[ix]
    if z<=len(t['gaps'][0])+len(t['gaps'][2]):continue
    xx,bb=make(t,z);v=len(levels(xx,bb,K)[0])
    if v>ub:raise ValueError(('invalid finite upper',z,v,ub))
    if record is None or v>record[1]:record=[ix,v]
   assert record is not None,z
   finite[z]=record;maxerr=max(maxerr,ub-record[1])
   if isinstance(record[0],int):use.add(record[0])
  if r%15==0:print('processed residue',r,'benefit',upper(n,early)-s,'current max',maxerr,flush=True)
 outdata=dict(rank=K,period=P,gain=G,early_upper=early,infinite=chosen,finite=finite,templates={i:templates[i]for i in sorted(use)},uniform_gap=maxerr)
 out.write_text(canonical(outdata)+'\n');verify(json.loads(out.read_text()),True)
if __name__=='__main__':
 c=argparse.ArgumentParser();c.add_argument('file',type=Path);c.add_argument('--assemble',action='store_true');c.add_argument('--fast',action='store_true');o=c.parse_args()
 if o.assemble:assemble(o.file)
 else:verify(json.loads(o.file.read_text()),o.fast)

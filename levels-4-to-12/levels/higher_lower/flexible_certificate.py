"""Assemble and verify straight finite rank maxima using several geometric periods."""
import argparse,json
from functools import lru_cache
from itertools import accumulate
from pathlib import Path
from math import lcm
from cap_extension import compact,make,enumerate_edges,extension

def bound(D,n):
    k,p,a=D['rank'],D['upper_period'],D['upper_onset']
    if n<a:return D['upper_base'][n-k]
    q,r=divmod(n-a,p)
    return D['upper_base'][a+r-k]+q*D['upper_gain']

def assemble(k,p,gain,a,table,out):
    T={int(n):int(v)for n,v in (r.split()for r in Path(table).read_text().splitlines())}
    D={'rank':k,'upper_period':p,'upper_gain':gain,'upper_onset':a,'upper_base':[T[n]for n in range(k,a+p)]}
    templates=[];pool=[];dedup=set()
    for h in sorted(Path('caps').glob(f'k{k}n*.json')):
        f=json.loads(h.read_text());step=f['p'];n0=f['n']
        if f['score']!=T[n0]:continue
        t=compact(f)
        fingerprint=(tuple(map(tuple,t['gaps'])),tuple(map(tuple,t['offsets'])))
        if fingerprint in dedup:continue
        dedup.add(fingerprint);reward=gain*step//p;assert reward*p==gain*step
        left=len(t['gaps'][0]);tail=len(t['gaps'][2]);phase=n0%step
        low=max(k,left+tail+2*step+2);low+=(n0-low)%step
        for n in range(low,n0+7*step,step):
            x,b=make(t,n)
            E=f['edges'] if n==n0 else enumerate_edges(x,b,k)
            if len(E)!=bound(D,n):continue
            cut=extension(t,n,E,reward)
            if cut is None:continue
            if n<a and any(bound(D,m+step)-bound(D,m)!=reward for m in range(n,a+step,step)):continue
            t={**t,'start':n,'cut':cut,'reward':reward};templates.append(t);pool.append((t,h.name));print('base',h.name,n,cut,flush=True);break
    if not templates:return
    L=lcm(*(t['period']for t in templates));best={};missingres=[]
    for r in range(L):
        can=[(i,t)for i,t in enumerate(templates)if (r-t['start'])%t['period']==0]
        if not can:missingres.append(r);continue
        best[r]=min(can,key=lambda it:it[1]['start'])[0]
    print('missing residues',missingres,flush=True)
    if missingres:return
    finite={};using={};holes=[]
    upper_finite=max(templates[i]['start'] for i in best.values())
    for n in range(k,upper_finite):
        preferred=best[n%L];t=templates[preferred]
        if n>=t['start']:continue
        can=[preferred]+[i for i,u in enumerate(templates) if i!=preferred and (n-u['start'])%u['period']==0]
        for i in can:
            u=templates[i]
            if n<=len(u['gaps'][0])+len(u['gaps'][2]):continue
            x,b=make(u,n)
            if len(enumerate_edges(x,b,k))==bound(D,n):
                using[n]=i;break
        else:
            if n==k:finite[n]=[list(range(n)),[0]*n];continue
            direct=[f for f in Path('finite').glob(f'k{k}n{n}_*.json')if json.loads(f.read_text())['score']==bound(D,n)]
            if not direct:holes.append(n);continue
            z=json.loads(direct[0].read_text());finite[n]=[list(accumulate(z['gaps'],initial=0)),z['offsets']]
    picked=sorted(set(best.values())|set(using.values()));mapping={i:j for j,i in enumerate(picked)}
    D.update(templates=[templates[i]for i in picked],period=L,cover=[mapping[best[r]]for r in range(L)],small_templates={str(n):mapping[i]for n,i in using.items()},finite=finite)
    Path(out).write_text(json.dumps(D,separators=(',',':'))+'\n')
    Path(f'holes{k}.json').write_text(json.dumps(holes));print('finite holes',holes,'direct',len(finite),'ngroups',len(picked),flush=True)

def verify(D):
    k=D['rank'];L=D['period'];T=D['templates'];assert len(D['cover'])==L
    for t in T:
        n=t['start'];p=t['period'];x,b=make(t,n);E=enumerate_edges(x,b,k)
        assert len(E)==bound(D,n) and t['cut']==extension(t,n,E,t['reward'])
        assert L%p==0 and t['reward']*D['upper_period']==p*D['upper_gain']
        for m in range(n,D['upper_onset']+p,p):assert bound(D,m+p)-bound(D,m)==t['reward']
    for r,i in enumerate(D['cover']):assert (r-T[i]['start'])%T[i]['period']==0
    for n in range(k,max(t['start']for t in T)):
        i=D['cover'][n%L]
        if n>=T[i]['start']:continue
        key=str(n)
        if key in D['small_templates']:
            t=T[D['small_templates'][key]];x,b=make(t,n)
        else:x,b=D['finite'][key]
        assert len(x)==len(b)==n and all(a<c for a,c in zip(x,x[1:]))
        assert len(enumerate_edges(x,b,k))==bound(D,n),(n,'finite')
    print('All finite sizes and all',L,'growing congruence classes verified at rank',k)
if __name__=='__main__':
    c=argparse.ArgumentParser();s=c.add_subparsers(dest='action');v=s.add_parser('verify');v.add_argument('cert');a=s.add_parser('assemble');a.add_argument('rank',type=int);a.add_argument('period',type=int);a.add_argument('gain',type=int);a.add_argument('onset',type=int);a.add_argument('table');a.add_argument('out');o=c.parse_args()
    if o.action=='verify':verify(json.loads(Path(o.cert).read_text()))
    else:assemble(o.rank,o.period,o.gain,o.onset,o.table,o.out)

"""Independent integer checks of finite rank-six certificates and their growing cores."""
import json
from itertools import accumulate,chain
from pathlib import Path

def compact(a):
    g,b=a['gaps'],a['offsets'];l,r=a['left'],a['right'];n=a['n'];p=a['p']
    template={'gaps':[g[:l],g[l:l+p],g[r-1:]],'offsets':[b[:l],b[l:l+p],b[r:]],'period':p}
    assert make(template,n)==(list(accumulate(g,initial=0)),b)
    return template

def make(data,n):
    gh,gp,gt=data['gaps'];bh,bp,bt=data['offsets'];p=data['period'];l=len(gh);v=len(gt)
    assert len(bh)==l and len(bt)==v and n>v+l and len(gp)==len(bp)==p
    gaps=gh+[gp[(i-l)%p] for i in range(l,n-v-1)]+gt
    off=bh+[bp[(i-l)%p] for i in range(l,n-v)]+bt
    x=list(accumulate(gaps,initial=0))
    assert len(x)==len(off)==n and min(gaps)>0
    return x,off

def enumerate_edges(x,off,k):
    n=len(x);y=[z*z+b for z,b in zip(x,off)];found=[]
    for i in range(n):
        for j in range(i+1,n):
            dx=x[j]-x[i];dy=y[j]-y[i];low=[];good=True
            # Long chords usually fail quickly on interior comparisons.
            for h in chain(range(i+1,j),range(i-1,-1,-1),range(j+1,n)):
                delta=dx*(y[h]-y[i])-dy*(x[h]-x[i])
                if delta==0:good=False;break
                if delta<0:
                    low.append(h)
                    if len(low)>=k:good=False;break
            if good and len(low)==k-1:found.append((i,j,low))
    return found

def extension(data,n,edges,reward):
    gh,gp,gt=data['gaps'];p=data['period']
    x,off=make(data,n);y=[z*z+b for z,b in zip(x,off)]
    u=len(gh)+p;v=n-len(gt)-p-1
    if u>=v:return None
    lo=0;hi=n
    for i,j,neg in edges:
        dx=x[j]-x[i];dy=y[j]-y[i]
        if min(i,j,*neg)<u or dy < 2*x[u-1]*dx:lo=max(lo,i+1)
        if max(i,j,*neg)>=v or dy > 2*x[v]*dx:hi=min(hi,i-p)
    return next((j for j in range(lo,hi+1) if sum(j<=i<j+p for i,_,_ in edges)==reward),None)

def report_caps():
    tables=dict(tuple(map(int,z.split()))for z in Path('finite6_table.txt').read_text().splitlines())
    found={}
    for path in sorted(Path('caps').glob('k6n*_*.json')):
        a=json.loads(path.read_text());n=a['n'];t=compact(a)
        cut=extension(t,n,a['edges'],53)
        print(n,'cap',a['left'],a['right'],'cut',cut,flush=True)
        if cut is None:continue
        lowest=n
        while lowest-len(t['gaps'][1])>max(6,len(t['gaps'][0])+len(t['gaps'][2])):
            m=lowest-t['period']
            if m not in tables:break
            x,b=make(t,m);edges=enumerate_edges(x,b,6)
            if len(edges)!=tables[m]:break
            j=extension(t,m,edges,53)
            if j is None:break
            lowest=m;cut=j
        print(n,'earliest',lowest,'cut',cut,flush=True)
        found[n%21]={**t,'start':lowest,'cut':cut}
    Path('rank6_templates_partial.json').write_text(json.dumps(found))
if __name__=='__main__':report_caps()

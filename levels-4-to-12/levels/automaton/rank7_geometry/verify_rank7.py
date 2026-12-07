"""Exact determinant and period-extension checks for every finite straight rank-seven target."""
import json
from itertools import accumulate
from pathlib import Path

def target(n):
    return 0 if n==7 else 19*n//7-13+(n in (11,18,29))-(n in (8,13,15,21))-3*(n==14)

def make(template,n):
    gh,gp,gt=template['gaps'];bh,bp,bt=template['offsets']
    assert len(gp)==len(bp)==7 and len(gh)==len(bh) and len(gt)==len(bt)
    l,r=len(gh),len(gt)
    assert n>l+r
    gaps=gh+[gp[(i-l)%7] for i in range(l,n-r-1)]+gt
    bias=bh+[bp[(i-l)%7] for i in range(l,n-r)]+bt
    assert len(gaps)==n-1 and len(bias)==n and min(gaps)>0
    return list(accumulate(gaps,initial=0)),bias

def rich_edges(x,bias):
    n=len(x);y=[t*t+b for t,b in zip(x,bias)]
    for i in range(n):
        for j in range(i+1,n):
            dx=x[j]-x[i];dy=y[j]-y[i];negative=[]
            for a in (*range(i+1,j),*range(i-1,-1,-1),*range(j+1,n)):
                s=dx*(y[a]-y[i])-dy*(x[a]-x[i])
                if s==0:break
                if s<0:
                    negative.append(a)
                    if len(negative)>6:break
            else:
                if len(negative)==6:yield i,j,negative

def main():
    data=json.loads(Path(__file__).with_name('rank7_coordinates.json').read_text())
    by={int(k):v for k,v in data['templates'].items()}
    assert sorted(by)==list(range(7))
    for r,t in sorted(by.items()):
        n=t['start'];assert n>=30 and n%7==r
        w=len(t['gaps'][0]);v=len(t['gaps'][2]);left=w+7;right=n-v-8;cut=t['cut']
        x,b=make(t,n);y=[t*t+a for t,a in zip(x,b)];edges=list(rich_edges(x,b))
        assert len(edges)==target(n)
        for i,j,below in edges:
            dx=x[j]-x[i];dy=y[j]-y[i]
            if i>=cut:assert min(i,j,*below)>=left and dy>=2*x[left-1]*dx
            if i<cut+7:assert max(i,j,*below)<right and dy<=2*x[right]*dx
        assert sum(cut<=i<cut+7 for i,j,g in edges)==19
        print(f'n={n}+7h gives {target(n)}+19h edges')
    for n in range(7,max(t['start'] for t in by.values())):
        t=by[n%7]
        if n>=t['start']:continue
        x,b=data['finite'].get(str(n),(None,None))
        if x is None:x,b=make(t,n)
        assert len(x)==len(b)==n and all(t<u for t,u in zip(x,x[1:]))
        assert sum(1 for edge in rich_edges(x,b))==target(n),(n,target(n))
    print('All growing classes and every finite prefix verified.')
if __name__=='__main__':main()

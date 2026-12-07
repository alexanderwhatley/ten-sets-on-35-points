"""Exact determinant and period-extension checks for every finite straight rank-nine target."""
import json
from itertools import accumulate
from pathlib import Path

def target(n):
    if n<9:return 0
    d=(9*(n==9)+4*(n==18)+3*(n in (10,19))+2*(n in (17,20))
       +(n in (11,12,14,15,16,21,22,23,25,26,27,28,29,30,31,34,35,36,68,69,70,71,74,122,123,124,176)))
    return (160*n+39)//53-18-d

def make(template,n):
    gh,gp,gt=template['gaps'];bh,bp,bt=template['offsets']
    assert len(gp)==len(bp)==53 and len(gh)==len(bh) and len(gt)==len(bt)
    l,r=len(gh),len(gt)
    assert n>l+r
    gaps=gh+[gp[(i-l)%53] for i in range(l,n-r-1)]+gt
    bias=bh+[bp[(i-l)%53] for i in range(l,n-r)]+bt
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
                    if len(negative)>8:break
            else:
                if len(negative)==8:yield i,j,negative

def main():
    data=json.loads(Path(__file__).with_name('rank9_coordinates.json').read_text())
    by={int(k):v for k,v in data['templates'].items()}
    assert sorted(by)==list(range(53))
    for r,t in sorted(by.items()):
        n=t['start'];assert n>=177 and n%53==r
        w=len(t['gaps'][0]);v=len(t['gaps'][2]);left=w+53;right=n-v-54;cut=t['cut']
        x,b=make(t,n);y=[t*t+a for t,a in zip(x,b)];edges=list(rich_edges(x,b))
        assert len(edges)==target(n)
        for i,j,below in edges:
            dx=x[j]-x[i];dy=y[j]-y[i]
            if i>=cut:assert min(i,j,*below)>=left and dy>=2*x[left-1]*dx
            if i<cut+53:assert max(i,j,*below)<right and dy<=2*x[right]*dx
        assert sum(cut<=i<cut+53 for i,j,g in edges)==160
        print(f'n={n}+53h gives {target(n)}+160h edges')
    for n in range(9,max(t['start'] for t in by.values())):
        t=by[n%53]
        if n>=t['start'] or n in data['missing']:continue
        x,b=data['finite'].get(str(n),(None,None))
        if x is None:x,b=make(t,n)
        assert len(x)==len(b)==n and all(t<u for t,u in zip(x,x[1:]))
        assert sum(1 for edge in rich_edges(x,b))==target(n),(n,target(n))
    print('All 53 growing classes and every supplied finite target verified. Unresolved sizes:',data['missing'])
if __name__=='__main__':main()

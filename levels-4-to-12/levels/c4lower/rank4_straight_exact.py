"""Exact integer certificate for the straight-line rank-four maximum, all n."""
from itertools import accumulate
from pathlib import Path
import json


def objective(n):
    return 21*n//10-6-(n in (8,12)) if n>=5 else 0


def array(template,n):
    xhead,xperiod,xtail=template['gaps']
    yhead,yperiod,ytail=template['bias']
    assert len(xhead)==len(yhead) and len(xtail)==len(ytail)
    w=len(xhead);v=len(xtail);period=len(xperiod)
    assert n>w+v and len(yperiod)==period==10
    gaps=xhead+[xperiod[(i-w)%period] for i in range(w,n-v-1)]+xtail
    offsets=yhead+[yperiod[(i-w)%period] for i in range(w,n-v)]+ytail
    x=list(accumulate(gaps,initial=0));curve=template['curve']
    assert len(x)==len(offsets)==n and min(gaps)>0
    y=[curve*t*t+h for t,h in zip(x,offsets)];return x,y


def edges(x,y):
    n=len(x);good={}
    for i in range(n):
        for j in range(i+1,n):
            dx=x[j]-x[i];dy=y[j]-y[i];below=[]
            for z in range(n):
                if z==i or z==j:continue
                det=dx*(y[z]-y[i])-dy*(x[z]-x[i]);
                if det==0:break
                if det<0:
                    below.append(z)
                    if len(below)>=4:break
            else:
                if len(below)==3:good[i,j]=below
    return good


def certify_extension(template,n,start):
    # Edges whose left endpoints belong to the middle block are copied.
    # For the rest of the base configuration, rich edges to the left stay
    # fixed while those to the right move by the full number of periods.
    x,y=array(template,n); curve=template['curve']; e=edges(x,y)
    w=len(template['gaps'][0]);v=len(template['gaps'][2]);
    # To add copies to the left cut the periodic block finishing at leftcut.
    # To add to the right cut the periodic block starting at rightcut.
    leftcut=w+10; rightcut=n-v-11
    assert leftcut<rightcut
    nmid=0
    for (i,j),below in e.items():
        lo=min(i,j,*below);hi=max(i,j,*below);den=x[j]-x[i];num=y[j]-y[i]
        if i>=start:
            # Left-shift any prefix, repeatedly copying [leftcut-10,leftcut).
            if lo<leftcut or num<2*curve*x[leftcut-1]*den:return False
        if i<start+10:
            # Right-shift the suffix and copy [rightcut,rightcut+10).
            if hi>=rightcut or num>2*curve*x[rightcut]*den:return False
        nmid+=start<=i<start+10
    return nmid==21 and len(e)==objective(n)


def main():
    folder=Path(__file__).parent;D=json.loads((folder/'rank4_coordinates.json').read_text())
    for r,template in enumerate(D['periodic']):
        n=template['start_size'];cut=template['middle'];assert n%10==r
        assert certify_extension(template,n,cut),(r,n,cut)
        print(f'n={n}+10h has {objective(n)}+21h certified edges, h>=0')
    for sn,coords in D['finite'].items():
        n=int(sn);x,y=coords;assert len(x)==len(y)==n
        assert len(edges(x,y))==objective(n)
    for n in range(4,max(q['start_size'] for q in D['periodic'])):
        template=D['periodic'][n%10]
        if n>=template['start_size'] or str(n) in D['finite']:continue
        x,y=array(template,n);assert len(edges(x,y))==objective(n),(n,len(edges(x,y)))
    print('All finite sizes verified.')

if __name__=='__main__':main()

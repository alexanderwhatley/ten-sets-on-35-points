"""Exact O(period * marks) checker for all integer translates of parabolic point orbits."""
import argparse,json
from math import isqrt
from pathlib import Path

def verify(data,return_below=False):
    x=data['x'];off=data['offset'];D=data['period_x'];k=data['rank'];p=len(x);marks=data['edges']
    assert len(off)==p and p and D>0 and x[-1]<x[0]+D and all(a<b for a,b in zip(x,x[1:]))
    assert len({tuple(e)for e in marks})==len(marks)
    def pt(t):
        q,r=divmod(t,p);u=x[r]+q*D;return u,u*u+off[r]
    total=[]
    for i,j in marks:
        assert 0<=i<p and i<j
        u,v=pt(i);s,t=pt(j);w=s-u;h=t-v
        A=w*D*D;bottom=[];equal=set()
        for r,X in enumerate(x):
            B=2*w*D*X-h*D
            C=w*(X*X+off[r]-v)-h*(X-u)
            disc=B*B-4*A*C
            if disc<0:continue
            z=isqrt(disc)
            if z*z==disc:
                for root in (-B-z,-B+z):
                    if root%(2*A)==0:equal.add(root//(2*A)*p+r)
            if disc:
                lim=isqrt(disc-1)
                lo=-((lim+B)//(2*A));hi=(lim-B)//(2*A)
                bottom.extend(q*p+r for q in range(lo,hi+1))
        assert equal=={i,j},(i,j,'ties',equal)
        assert len(bottom)==k-1,(i,j,'below',bottom)
        total.append(sorted(bottom))
    return total if return_below else len(total)
if __name__=='__main__':
    c=argparse.ArgumentParser();c.add_argument('witness',nargs='+')
    for path in c.parse_args().witness:
        dat=json.loads(Path(path).read_text());print(path,verify(dat),'rank edges per',len(dat['x']),'labels')

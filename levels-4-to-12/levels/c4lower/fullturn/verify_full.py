"""Standalone integer and analytic verification of all-direction k-set lower bounds.

Usage: python verify_full.py 4 5 6 7 8. The libm calls propose integer
coordinates. All finite halfplane counts then use only exact arithmetic.
"""
from pathlib import Path
from math import cos,sin,pi
import json,sys
from ring_bounds import behavior,expand
from wrap_finite import finite,Box
from verify3 import count

def goal(k,n):
    if k==4:return 21*n//10
    if k==5:return 7*n//3-int(n%3==0 and n%18!=0)
    if k==6:return 53*n//21-int(n in (23,25,46,67))
    if k==7:return 19*n//7-int(n%7 in (3,6))
    if k==8:return 43*n//15-int(n in (37,44,52))
    raise ValueError(k)

def corrected(T,n,bc):
    x,b,e,L,_=expand(T,n);d=T['d'];p=T['p'];s=sum(T['g'][d:])/p;omega=2*pi*s/L;mag=10**13;pts=[]
    for i,xi in enumerate(x):
        j=i if i<d else d+(i-d)%p;rad=mag/(1+omega**2*(bc[j]/10**6)/2);a=2*pi*xi/L;pts.append((round(rad*cos(a)),round(rad*sin(a))))
    tree=Box(pts);seen=set()
    for i,row in enumerate(e):
        for sep in row:
            j=(i+sep)%n;assert i!=j and (i,j)not in seen;seen.add((i,j))
            xi,yi=pts[i];xj,yj=pts[j];A,B=yi-yj,xj-xi
            assert tree.query(A,B,-A*xi-B*yi)==(T['k']-1,2),(n,i,j)
    return len(seen)

def verify_k(k):
    root=Path(__file__).parent;D=json.loads((root/f'full{k}_certificates.json').read_text());Ts=D['templates'];corr=D['radii'];sm=D['small'];earliest=3*k-1
    for r,T in enumerate(Ts):
        P=T['p'];d=T['d'];assert d%P==r and T['k']==k and len(T['e'])==len(T['g'])==len(T['b'])==d+P
        assert min(T['g'])>0 and min(T['b'])>=0 and all(row==sorted(set(row)) and all(v>0 for v in row)for row in T['e'])
        base,stop,L,boundL,types,Dmax=behavior(T);assert len(types)>0 and L>=2*Dmax and boundL>0
        def edges_goal(n):return sum(map(len,T['e'][:d]))+(n-d)//P*sum(map(len,T['e'][d:]))
        assert edges_goal(base)==goal(k,base) and edges_goal(base+P)==goal(k,base+P)
        print(f'rank {k}, residue {r}: analytic bound covers n >= {stop}',flush=True)
        for n in range(earliest+(r-earliest)%P,stop,P):
            if str(n) in sm:
                pts=sm[str(n)];assert len(pts)==n and len(set(map(tuple,pts)))==n and count(pts,k)>=goal(k,n),(n,'small')
            elif str(n) in corr:
                assert corrected(T,n,corr[str(n)])==goal(k,n)
            else:
                assert n>=d+P,(k,n,'missing finite input');pts,bad=finite(T,n);assert not bad and edges_goal(n)==goal(k,n),(k,n,bad[:4])
    print(f'All rank-{k} sizes verified.')

if __name__=='__main__':
 for k in map(int,sys.argv[1:] or [4]):verify_k(k)

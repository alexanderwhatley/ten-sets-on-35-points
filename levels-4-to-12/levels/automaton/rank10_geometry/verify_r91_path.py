"""Verify a strict periodic path of rank-ten realizations and the exact r91 cap.
A segment interpolates the period gaps and additive heights linearly. Signed
orientation along it is a cubic certified over the entire closed interval.
"""
import json,math
from itertools import accumulate,chain
from pathlib import Path
HERE=Path(__file__).resolve().parent
def rich_chords(x,b):
    n=len(x);y=[u*u+z for u,z in zip(x,b)]
    for i in range(n):
        for j in range(i+1,n):
            dx=x[j]-x[i];dy=y[j]-y[i];lo=[]
            for u in chain(range(i+1,j),range(i-1,-1,-1),range(j+1,n)):
                s=dx*(y[u]-y[i])-dy*(x[u]-x[i])
                if s==0:break
                if s<0:
                    if len(lo)==9:break
                    lo.append(u)
            else:
                if len(lo)==9:yield i,j,lo

def bezier_positive(b,depth=0):
    if min(b)>0:return True
    if b[0]<=0 or b[3]<=0 or depth>=22:return False
    a,c,d,e=b;mid=a+3*c+3*d+e
    return bezier_positive((8*a,4*(a+c),2*(a+2*c+d),mid),depth+1)and bezier_positive((mid,2*(c+2*d+e),4*(d+e),8*e),depth+1)
def segment(v,w,orb,details=False):
    g,b=v;h,c=w;p=97;D=sum(g);assert len(g)==len(h)==len(b)==len(c)==p and min(g+h)>0 and sum(h)==D
    x=list(accumulate(g,initial=0));y=list(accumulate(h,initial=0));maxB=max(map(abs,b+c));Lnum=0
    def pos(X,i):q,r=divmod(i,p);return q*D+X[r]
    for i,j,low in orb:
        u=pos(x,j)-pos(x,i);a=pos(y,j)-pos(y,i)
        # Integer ceiling of |marked slope−2x_i| in period units, accounting for
        # interpolated u plus a ratio of affine functions of the parameter.
        m=(max(u,a)+D-1)//D+max((abs(b[j%p]-b[i%p])+D*u-1)//(D*u),(abs(c[j%p]-c[i%p])+D*a-1)//(D*a));Lnum=max(Lnum,m)
    R=Lnum+3+(2*maxB+D*D-1)//(D*D);C=(R+2)*p;X={i:pos(x,i)for i in range(-C,p+C+1)};Y={i:pos(y,i)for i in range(-C,p+C+1)};bad=[];test=0
    for i,j,low in orb:
        assert 0<=i<p and j>i and len(low)==len(set(low))==9;neg=set(low);u=X[j]-X[i];du=Y[j]-Y[i]-u;v0=b[j%p]-b[i];dv=c[j%p]-c[i]-v0
        for z in range(i-C,i+C+1):
            if z in (i,j):continue
            t=X[z]-X[i];dt=Y[z]-Y[i]-t;zz=z%p;sg=-1 if z in neg else 1
            if min(abs(t),abs(t+dt))>R*D and t*(t+dt)>0:assert sg==1;continue
            # det=u*t*(t-u)+u*(b_z-b_i)−(b_j-b_i)*t.
            h0=b[zz]-b[i];dh=c[zz]-c[i]-h0;v=t-u;dv0=dt-du
            f0=u*t*v+u*h0-v0*t
            f1=(du*t+u*dt)*v+u*t*dv0+du*h0+u*dh-dv*t-v0*dt
            f2=du*dt*v+(du*t+u*dt)*dv0+du*dh-dv*dt
            f3=du*dt*dv0
            B=(sg*3*f0,sg*(3*f0+f1),sg*(3*f0+2*f1+f2),sg*3*(f0+f1+f2+f3))
            if not bezier_positive(B):
                bad.append((i,j,z)); 
                if not details:return False
            test+=1
    return (test,R,bad)if details else True
def verify(data):
    p=97;T=data['donor'];n=T['n'];l,r=T['left'],T['right'];G,Bc=T['gaps'],T['offsets'];x=list(accumulate(G,initial=0));Y=[v*v+b for v,b in zip(x,Bc)];E=list(rich_chords(x,Bc));assert n%p==91 and len(E)==307*n//p-20
    for i in range(l,r-1):assert G[i]==G[l+(i-l)%p]
    for i in range(l,r):assert Bc[i]==Bc[l+(i-l)%p]
    lo,hi=0,n;u=l+p;v=r-p-1
    for i,j,low in E:
        dx=x[j]-x[i];dy=Y[j]-Y[i]
        if min(i,j,*low)<u or dy<2*x[u-1]*dx:lo=max(lo,i+1)
        if max(i,j,*low)>=v or dy>2*x[v]*dx:hi=min(hi,i-p)
    cut=next(j for j in range(lo,hi+1)if sum(j<=i<j+p for i,_,_ in E)==307)
    d0=data['donor_scale'];db=data['donor_bias_shift'];nodes=data['path'];assert nodes[-1][0]==[d0*z for z in G[l:l+p]]and nodes[-1][1]==[d0*d0*z-db for z in Bc[l:l+p]]
    folder=HERE.parent.parent/'higher_lower'
    w=json.loads((folder/'r307_relative_witness.json').read_text()); source=json.loads((folder/'r307_geometry.json').read_text())['edges']; phase=data['native_phase']; sign=data['orientation']; scale=data['native_scale']; bias=data['native_bias_shift']
    gaps=[v-u for u,v in zip(w['x'],w['x'][1:]+[w['period_x']])]
    assert nodes[0][0]==[scale*gaps[(phase+sign*i-(sign<0))%p]for i in range(p)]
    assert nodes[0][1]==[scale*scale*w['offset'][(phase+sign*i)%p]-bias for i in range(p)]
    orb=[]
    for i,j,low in source:
        a,b=sorted((sign*(i-phase),sign*(j-phase)));off=a//p*p;orb.append([a-off,b-off,sorted(sign*(v-phase)-off for v in low)])
    assert sorted(orb)==sorted(data['orbits']) and len(orb)==307
    for j,(a,b) in enumerate(zip(nodes,nodes[1:])):
        checks,R,bad=segment(a,b,data['orbits'],True);assert not bad,(j,bad[:8]);print('certified cubic segment',j,'signs',checks,'remote cutoff',R,'periods',flush=True)
    print('r91 donor',n,len(E),'guarded cut',cut,'and a strict homotopy of its 307 native edge orbits to the common chart.',flush=True)
if __name__=='__main__':verify(json.loads((HERE/'r91_path.json').read_text()))

"""Integer lower certificate for the exact affine rank-five level sizes."""
import json
from itertools import accumulate
from pathlib import Path

P=18
REWARD=42
K=5
# Pseudoline maximizing counts for five through thirty-nine points. The full
# DP-vector recurrence V_40=V_22+42 extends this table eighteen steps at a time.
BASE=(0,5,8,10,12,13,17,19,22,24,26,29,31,33,36,38,40,43,45,47,49,52,54,57,59,61,64,66,68,71,73,75,78,80,82)

def target(n):
    if n<22:return BASE[n-5]
    periods,remainder=divmod(n-22,P)
    return BASE[22-5+remainder]+REWARD*periods

def array(t,n):
    xh,xp,xt=t['gaps'];yh,yp,yt=t['bias'];w=len(xh);v=len(xt)
    assert len(yh)==w and len(yt)==v and len(xp)==len(yp)==P and n>w+v
    gaps=xh+[xp[(i-w)%P] for i in range(w,n-v-1)]+xt
    off=yh+[yp[(i-w)%P] for i in range(w,n-v)]+yt
    x=list(accumulate(gaps,initial=0));C=t['curve']; assert C>0 and min(gaps)>0
    return x,[C*xj*xj+b for xj,b in zip(x,off)]

def edges(x,y):
    marked={}
    for i in range(len(x)):
        for j in range(i+1,len(x)):
            dx=x[j]-x[i];dy=y[j]-y[i];low=[]
            for z in range(len(x)):
                if z==i or z==j:continue
                det=dx*(y[z]-y[i])-dy*(x[z]-x[i])
                if not det:break
                if det<0:
                    low.append(z)
                    if len(low)>=K:break
            else:
                if len(low)==K-1:marked[i,j]=low
    return marked

def certified_starts(t,n):
    x,y=array(t,n);C=t['curve'];M=edges(x,y);u=len(t['gaps'][0])+P;v=n-len(t['gaps'][2])-P-1
    if u>=v or len(M)!=target(n):return []
    lower,upper=0,n
    for (i,j),neg in M.items():
        den=x[j]-x[i];num=y[j]-y[i]
        if min(i,*neg)<u or num<2*C*x[u-1]*den:lower=max(lower,i+1)
        if max(j,*neg)>=v or num>2*C*x[v]*den:upper=min(upper,i-P)
    return [b for b in range(lower,upper+1) if sum(b<=i<b+P for (i,j) in M)==REWARD]

def main():
    data=json.loads(Path(__file__).with_name('rank5_coordinates.json').read_text())
    for r,t in enumerate(data['periodic']):
        n=t['start_size'];b=t['middle'];assert n%P==r and b in certified_starts(t,n)
        print(f'n={n}+18h: {target(n)}+42h certified rank-five chords')
    for key,(x,y) in data['finite'].items():
        n=int(key);assert n==len(x)==len(y) and all(a<b for a,b in zip(x,x[1:]))
        assert len(edges(x,y))==target(n)
    for n in range(5,max(t['start_size'] for t in data['periodic'])):
        t=data['periodic'][n%P]
        if n>=t['start_size'] or str(n) in data['finite']:continue
        x,y=array(t,n);assert len(edges(x,y))==target(n)
    print('All finite sizes verified.')

if __name__=='__main__':main()

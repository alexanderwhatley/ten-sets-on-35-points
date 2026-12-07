"""Certify the eventual rank-ten point construction using only Python integers."""
import json,itertools
from pathlib import Path
from fractions import Fraction as Q
from bisect import bisect_left,bisect_right
from itertools import accumulate,chain
DATA=json.loads((Path(__file__).resolve().parent/'coordinates.json').read_text())
P=97
G=307
BONUS={5,6,12,18,30,35,42,48,60,72,90}
def upper(n):return G*n//P-20+int(n%P in BONUS)
def chart(r):return DATA['charts'][str(r)]
def verify_tiles(tiles,D):
 names=tuple(tiles);positions={};lefts=[];rights=[]
 for a,b in itertools.product(names,repeat=2):
  A,B=tiles[a],tiles[b];xs=A['x']+[A['period']+z for z in B['x']];bs=A['b']+B['b'];d=A['period']+B['period'];assert d>=2*D
  lefts.append([(x-d,y)for x,y in zip(xs,bs)if x-d>=-2*D]);rights.append([(x,y)for x,y in zip(xs,bs)if x<=2*D])
 def signs(points,u,bo,dx,rel):
  lo=eq=0
  for t,b in points:
   v=t-u
   if abs(v)>2*D:continue
   z=dx*(v*v+b-bo)-rel*v;lo+=z<0;eq+=z==0
  return lo,eq
 for name,S in tiles.items():
  X=S['x'];B=S['b'];d0=S['period'];h=len(X);middle=list(zip(X,B));rs=[[ (x+d0,b)for x,b in q]for q in rights]
  assert all(2*abs(b)<=D*D for b in B)
  for i,j,xj,bj in S['edge']:
   u=X[i];bo=B[i];dx=xj-u;rel=dx*dx+bj-bo
   if abs(rel)>dx*D:return False
   if j>=h:
    for v in tiles.values():
     if (v['x'][j-h]+d0,v['b'][j-h])!=(xj,bj):return False
   z=signs(middle,u,bo,dx,rel);L=set(signs(q,u,bo,dx,rel) for q in lefts);R=set(signs(q,u,bo,dx,rel)for q in rs)
   if len(L)>1 or len(R)>1:return False
   l=L.pop();r=R.pop()
   if (z[0]+l[0]+r[0],z[1]+l[1]+r[1])!=(9,2):return False
 return True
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

def make(r,pad,halo):
 data=chart(r);A=data['donor'];old=A['n'];l=A['left'];right=A['right'];ng,nb=data['path'][0];fg,fb=data['path'][-1]
 nphase=data['native_phase']; assert data['orientation']==1
 seams={w['direction']:w for w in DATA['seams'][str(r)]};s,t=seams[0],seams[1];den=s['den'];assert t['den']==den and s['dx']==t['dx']==0
 w=DATA['reference'];wg=[q-p for p,q in zip(w['x'],w['x'][1:]+[w['period_x']])];scale=data['native_scale'];shift=data['native_bias_shift'];ds=data['donor_scale'];dh=data['donor_bias_shift'];DO=sum(ng);D=DO*den;assert sum(fg)==DO==scale*w['period_x']
 assert ng==[scale*wg[(nphase+i)%P]for i in range(P)]and nb==[scale**2*w['offset'][(nphase+i)%P]-shift for i in range(P)]
 g=A['gaps'];b=A['offsets'];assert fg==[ds*z for z in g[l:l+P]] and fb==[ds**2*z-dh for z in b[l:l+P]]
 xo=list(accumulate(g,initial=0));E=list(rich_chords(xo,b));assert len(E)==upper(old);cut=old//2
 # c1,c2 are written in the expanded donor's label order. At each seam,
 # horizontal origins coincide. All vertical gauge terms are affine in x.
 c1=l+s['cut']+pad*P;z=c1+((41-nphase-s['cut'])%P)+halo*P;c2=z+(t['cut']-(z-l))%P+halo*P
 k=max(0,(c2+pad*P-(right-1)+P-1)//P);N=old+k*P
 assert l<=c1<z<c2<N-(old-right)
 def gap(i):
  j=(i-l)%P
  if c1<=i<c2:return ng[j]
  if i<l:return ds*g[i]
  if i<N-(old-right)-1:return fg[j]
  return ds*g[i-k*P]
 def b0(i):
  j=(i-l)%P
  if c1<=i<c2:return nb[j]
  if i<l:return ds*ds*b[i]-dh
  if i<N-(old-right):return fb[j]
  return ds*ds*b[i-k*P]-dh
 X=list(accumulate((den*gap(i) for i in range(N-1)),initial=0));B=[den*den*(b0(i)+shift) for i in range(N)]
 for i,x in enumerate(X):
  if i<c1:B[i]-=s['height']*den*DO*DO+s['slope']*DO*(x-X[c1])
  if i>=c2:B[i]+=t['height']*den*DO*DO+t['slope']*DO*(x-X[c2])
 # Target marks: cut the old list at an interior origin, keep the two
 # boundaries and allocate native edge orbits to each inserted origin.
 pairs=[(i,j)if i<cut else(i+k*P,j+k*P)for i,j,_ in E]
 template=[[]for _ in range(P)]
 for i,j,low in data['orbits']:template[i].append(j-i)
 for i in range(cut,cut+k*P):pairs.extend((i,i+d)for d in template[(i-l)%P])
 assert len(pairs)==len(set(pairs))==upper(N)
 return X,B,pairs,z,c1,c2,D,nphase,l
def classify(donors,tiles):
 candidates={}
 for r,(n,s) in donors.items():
  for a in range(P):
   for b in range(P):
    v=n+a*len(tiles['5']['x'])+b*len(tiles['7']['x']);h=s+a*len(tiles['5']['edge'])+b*len(tiles['7']['edge'])
    if h==upper(v)and(v%P not in candidates or v<candidates[v%P][0]):candidates[v%P]=(v,r,a,b,h)
 return candidates
def certify(r,pad,halo,t):
 x,b,e,z,left,right,D,ph,l=make(r,pad,halo);N=len(x);ts=t['tiles'];Dt=t['D'];cut=x[z];native=ts['0'];rows=[set()for _ in range(P)]
 for i,j,_,_ in native['edge']:rows[i].add(j-i)
 for w in ts.values():
  assert w['x'][0]==0 and all(a<b for a,b in zip(w['x'],w['x'][1:]+[w['period']])) and w['period']>=Dt
  assert len(w['x'])==len(w['b']) and len(w['edge'])==len({(i,j)for i,j,_,_ in w['edge']})
  for i,j,xx,bb in w['edge']:
   assert 0<=i<len(w['x'])and j>i
   if j<len(w['x']):assert (xx,bb)==(w['x'][j],w['b'][j])
  assert min(w['b'])*50>=-Dt*Dt and max(w['b'])*10<=Dt*Dt
  for i,j,xx,bb in w['edge']:
   dx=xx-w['x'][i];assert dx>0 and 2*abs(dx*dx+bb-w['b'][i])<=Dt*dx
 def nt(i):
  q,j=divmod(i-z,P);return q*Dt+native['x'][j],native['b'][j]
 def same(i):
  xx,bb=nt(i);return (x[i]-cut)*Dt==xx*D and b[i]*Dt*Dt==bb*D*D
 # Each actual outer site that differs from the reference ray is strictly
 # above any interior marked chord, even with its origin at the insertion cut.
 # The lower bound increases for all larger origin distances.
 assert cut-x[0]>=D and x[-1]-cut>=D
 for i in range(N):
  g=abs(x[i]-cut)
  if g<=D:assert same(i),(r,i,'one-period contact')
  else:assert 10*g*g-5*g*D+10*b[i]-D*D>0,(r,i,'outer point visible from cut')
 # The reference abscissa interval of length D on each side matches exactly.
 # This check prevents an unrepresented reference site at the first real gap.
 for i in range(z-P,z+P+1):assert same(i)
 base=0;native_count=0;isolated=0
 bmin=min(min(b),-(D*D+49)//50)
 for i,j in e:
  u=x[i];bb=b[i];dx=x[j]-u;rel=dx*dx+b[j]-bb
  # Check the geometric lower count on the initial donor. Beyond (relative)
  # radius R, all actual and tile sites are strictly above on either side.
  R=1
  while R*D*dx<=abs(rel)or (R*R*D*D+bmin-bb)*dx<=abs(rel)*R*D:R+=1
  lo=eq=opposite_nonpositive=0
  for h in range(bisect_left(x,u-R*D),bisect_right(x,u+R*D)):
   v=x[h]-u;c=dx*(v*v+b[h]-bb)-rel*v;lo+=c<0;eq+=c==0;opposite_nonpositive+=(c<=0 and (h<z)!=(i<z))
  assert(lo,eq)==(9,2),(r,i,j,lo,eq)
  base+=1
  g=abs(cut-u);toward=rel if i<z else -rel
  if not opposite_nonpositive and 2*g*dx>=toward and (50*g*g-D*D-50*bb)*dx>50*toward*g:
   assert i>=z or j<z;isolated+=1;continue
  assert same(i)and same(j)and j-i in rows[(i-z)%P],(r,i,j,'not an isolated or native mark')
  assert 2*abs(rel)<=D*dx and 10*bb<=D*D
  native_count+=1
 print('donor',r,'n',N,'marks',base,'isolated',isolated,'remaining marked rows native',native_count,'insertion cut',z,'compact one-period contexts certified',flush=True)
 assert base==upper(N)
 return N,base
def main():
 t=DATA['blocks']
 assert {s:(len(v['x']),len(v['edge']))for s,v in t['tiles'].items()}=={'0':(97,307),'5':(164,519),'7':(152,481)}
 assert verify_tiles(t['tiles'],t['D'])
 d={r:certify(r,0,1,t)for r in (35,91)}
 best=classify(d,t['tiles'])
 assert set(best)==set(range(97))
 last=max(q[0]for q in best.values())-97
 assert last==2461
 print('All 97 residues certified for every n >=',last+1)
if __name__=='__main__':main()

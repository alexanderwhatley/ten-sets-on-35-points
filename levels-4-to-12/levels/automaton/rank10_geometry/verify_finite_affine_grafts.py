"""Check explicit finite integer point drawings with a native insertion interval.
Only Python's standard library is used. Lengths are normalized against one
horizontal period D. The interchangeable tiles are verified independently.
"""
import argparse,json,sys
from bisect import bisect_left,bisect_right
from itertools import accumulate
from pathlib import Path
from fractions import Fraction as Q
from verify_r91_path import rich_chords
HERE=Path(__file__).resolve().parent
HIGH=HERE.parent.parent/'higher_lower'
sys.path.insert(0,str(HIGH))
from compact_defect_tiles import check as verify_tiles
P=97
G=307
BONUS={5,6,12,18,30,35,42,48,60,72,90}
def upper(n):return G*n//P-20+int(n%P in BONUS)
def read(path):return json.loads(path.read_text())
def chart(r):
 return read((HERE/'r91_path.json') if r==91 else HIGH/f'rank10_r{r}_transport.json')
def make(r,pad,halo):
 data=chart(r);A=data['donor'];old=A['n'];l=A['left'];right=A['right'];ng,nb=data['path'][0];fg,fb=data['path'][-1]
 nphase=data['native_phase']; assert data['orientation']==1
 seams={w['direction']:w for w in read(HERE/f'r{r}_affine_seams.json')};s,t=seams[0],seams[1];den=s['den'];assert t['den']==den and s['dx']==t['dx']==0
 w=read(HIGH/'r307_relative_witness.json');wg=[q-p for p,q in zip(w['x'],w['x'][1:]+[w['period_x']])];scale=data['native_scale'];shift=data['native_bias_shift'];ds=data['donor_scale'];dh=data['donor_bias_shift'];DO=sum(ng);D=DO*den;assert sum(fg)==DO==scale*w['period_x']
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
def certify(r,pad,halo,tiles):
 x,b,e,z,left,right,D,ph,l=make(r,pad,halo);n=len(x);t=tiles['tiles'];Dt=tiles['D']
 # All drawing and tile heights are written in the same uncentered native gauge.
 bound=max([Q(abs(a),D*D)for a in b]+[Q(1,2)]);slope=max([Q(1)]+[abs(Q((x[j]-x[i])**2+b[j]-b[i],(x[j]-x[i])*D))for i,j in e]);width=max(Q(x[j]-x[i],D)for i,j in e);R=1
 while R<=slope or R*R-R*slope<=2*bound or R<=width:R+=1
 tests=0
 for i,j in e:
  xi=x[i];dx=x[j]-xi;bb=b[i];rel=dx*dx+b[j]-bb;lo=eq=0
  for v in range(bisect_left(x,xi-R*D),bisect_right(x,xi+R*D)):
   dd=x[v]-xi;c=dx*(dd*dd+b[v]-bb)-rel*dd;lo+=c<0;eq+=c==0
  assert (lo,eq)==(9,2),(r,i,j,lo,eq)
  tests+=1
 assert x[z]-x[left]>=(R+2)*D and x[right]-x[z]>=(R+2)*D,(r,R,float(slope),float(bound),z,left,right)
 # A complete native compact block occurs directly to each side of the cut.
 # Check each relevant row of the original drawing against the actual compact
 # tile rather than identifying phase conventions between two independent codes.
 native=t['0'];rows=[set()for _ in range(P)]
 for i,j,_,_ in native['edge']:rows[i].add(j-i)
 def nt(i):
  q,j=divmod(i-z,P);return (q*Dt+native['x'][j],native['b'][j])
 i0=bisect_left(x,x[z]-(R+2)*D);i1=bisect_right(x,x[z]+(R+2)*D)
 for i in range(i0,i1):
  xx,bb=nt(i);assert (x[i]-x[z])*Dt==xx*D and b[i]*Dt*Dt==bb*D*D,(r,i)
 for i,j in e:
  if abs(x[i]-x[z])<=R*D:assert j-i in rows[(i-z)%P],(r,i,j,'native marks')
 print('donor',r,'n',n,'marks',tests,'insertion cut',z,'max |bias|',float(bound),'max slope',float(slope),'integer remote cutoff',R,'native room',((x[z]-x[left])//D,(x[right]-x[z])//D),flush=True)
 return n,len(e)
def classify(donors,tiles):
 candidates={}
 for r,(n,s) in donors.items():
  for a in range(P):
   for b in range(P):
    v=n+a*len(tiles['5']['x'])+b*len(tiles['7']['x']);h=s+a*len(tiles['5']['edge'])+b*len(tiles['7']['edge'])
    if h==upper(v)and(v%P not in candidates or v<candidates[v%P][0]):candidates[v%P]=(v,r,a,b,h)
 return candidates
def main():
 c=argparse.ArgumentParser();c.add_argument('--residues',nargs='*',type=int,default=[35,91]);c.add_argument('--pad',type=int,default=1);c.add_argument('--halo',type=int,default=8);c.add_argument('--check-tiles',action='store_true');c.add_argument('--write',type=Path);o=c.parse_args();t=read(HIGH/'rank10_compact_tiles.json')
 assert {s:(len(x['x']),len(x['edge']))for s,x in t['tiles'].items()}=={'0':(97,307),'5':(164,519),'7':(152,481)}
 if o.check_tiles:assert verify_tiles(t['tiles'],t['D'])
 d={r:certify(r,o.pad,o.halo,t)for r in o.residues};cand=classify(d,t['tiles']);s=max(v[0]for v in cand.values())-P+1
 print('ordinary formula proved on',len(cand),'residues for n >=',s,'exceptional residues',sorted(set(range(P))-cand.keys()),'largest base',max(cand.values()),flush=True)
 if o.write:o.write.write_text(json.dumps(dict(pad=o.pad,halo=o.halo,onset=s,plans=cand),separators=(',',':'))+'\n')
if __name__=='__main__':main()

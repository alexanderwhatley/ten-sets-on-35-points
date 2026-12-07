// Find and reconstruct maximum finite paths conditioned on a fixed labeled
// density cycle. The forward transfer uses independent destination arrays per
// thread. Only one copy of the 1.55GB CSR is needed at rank ten.
#define PHYSICAL_PROJECTED_LIBRARY
#include "physical_projected.cpp"
#include <cstdio>
struct PackedFile{
    FILE *f;vector<long> offsets;size_t width;vector<char> buffer;
    explicit PackedFile(size_t n):f(tmpfile()),width(n),buffer(ZSTD_compressBound(n)){assert(f);}
    ~PackedFile(){fclose(f);}
    void add(const void*p){fseek(f,0,SEEK_END);offsets.push_back(ftell(f));auto z=ZSTD_compress(buffer.data(),buffer.size(),p,width,1);assert(!ZSTD_isError(z));fwrite(&z,sizeof(z),1,f);assert(fwrite(buffer.data(),1,z,f)==z);}
    void get(int j,void*p){fseek(f,offsets.at(j),SEEK_SET);size_t z;assert(fread(&z,sizeof(z),1,f)==1&&fread(buffer.data(),1,z,f)==z);assert(ZSTD_decompress(p,width,buffer.data(),z)==width);}
};
struct Step {uint32_t u,v;uint16_t ends,starts;};
struct Plan {int l=-1,r=-1,h=-1;};
int target(int n){int r=n%35;static constexpr uint64_t extra=(1ULL<<2)|(1ULL<<5)|(1ULL<<10)|(1ULL<<11)|(1ULL<<15)|(1ULL<<16)|(1ULL<<17)|(1ULL<<21)|(1ULL<<22)|(1ULL<<23)|(1ULL<<26)|(1ULL<<27)|(1ULL<<28)|(1ULL<<29)|(1ULL<<32)|(1ULL<<34);return 111*n/35-21+((extra>>r)&1);}
Mask recover(const Mapped&g,int u,int v){Builder b(g.k,g.state[u],0,0);int score=-1;Mask found{};for(auto&x:b.out)if(x.state==g.state[v]&&x.score>score){score=x.score;found={x.ends,x.starts};}assert(score>=0);return found;}
int main(int argc,char**argv){
 if(argc<7)return 2;int k=10,T=atoi(argv[1]),repeat=atoi(argv[2]),threads=atoi(argv[6]);omp_set_num_threads(threads);int ct=0;for(int j=0;j<k;j++)for(int i=0;i<=j;i++)tri[i][j]=ct++;for(int i=0;i<=k;i++)tri[i][k]=63;
 Mapped g(k,argv[3]);Prefix left(k*2,k,k);Disjoint cap(caps(left,k));vector<Step> cycle;ifstream cc(argv[4]);int u,v,e,s;while(cc>>u>>v>>e>>s)cycle.push_back({uint32_t(u),uint32_t(v),uint16_t(e),uint16_t(s)});int P=cycle.size(),gain=0;
 for(int j=0;j<P;j++){auto&a=cycle[j];Builder b(k,g.state[a.u],0,0);bool ok=false;for(auto x:b.out)ok|=x.state==g.state[a.v]&&x.ends==a.ends&&x.starts==a.starts;assert(ok&&a.v==cycle[(j+1)%P].u);gain+=popcount(a.ends);}assert(P>0&&gain*35==111*P);
 vector<Score> f(g.S,no_score),r(g.S),w(g.S);vector<uint32_t> pred(g.S);for(auto&[m,i]:left.history.back())f[g.id.at(m)]=i.score;
 #pragma omp parallel for schedule(static)
 for(int i=0;i<g.S;i++)r[i]=k+cap(g.state[i]).score;
 vector<vector<uint32_t>> local(threads,vector<uint32_t>(g.S));vector<vector<int>> fv,rv;PackedFile parents(g.S*sizeof(uint32_t)),values(g.S*sizeof(Score));constexpr int bits=23;assert(g.S<(1<<bits));
 for(int t=0;t<=T;t++){
  values.add(r.data());vector<int> a,b;for(auto x:cycle){a.push_back(f[x.u]);b.push_back(r[x.u]);}fv.push_back(move(a));rv.push_back(move(b));if(t%10==0)cerr<<"layer "<<t<<endl;if(t==T)break;
  #pragma omp parallel
  {
   int id=omp_get_thread_num();auto&best=local[id];fill(best.begin(),best.end(),0);int lb=(int64_t)g.S*id/threads,ub=(int64_t)g.S*(id+1)/threads;
   for(int i=lb;i<ub;i++)if(f[i]>=0){assert(f[i]+1+10<(1<<(32-bits)));uint32_t base=(uint32_t(f[i]+1)<<bits)|i;for(uint32_t q=g.of[i];q<g.of[i+1];q++){uint32_t ar=g.arc[q],dst=ar>>4,val=base+((ar&15)<<bits);best[dst]=max(best[dst],val);}}
  }
  #pragma omp parallel for schedule(static)
  for(int i=0;i<g.S;i++){uint32_t best=0;for(auto&ar:local)best=max(best,ar[i]);f[i]=best?(best>>bits)-1:no_score;pred[i]=best&((1<<bits)-1);}
  parents.add(pred.data());g.step(r,w);r.swap(w);
 }
 vector<Plan> plans(P);
 for(int i=0;i<=T;i++)for(int j=0;j<=T;j++)for(int h=0;h<P;h++){
  int n=2*k+i+j;if(fv[i][h]+rv[j][h]!=target(n))continue;auto&z=plans[n%P];if(z.l<0||pair{i+j,max(i,j)}<pair{z.l+z.r,max(z.l,z.r)})z={i,j,h};}
 vector<vector<Mask>> init(P),period(P),tail(P),right(P);vector<int>state(P);for(int i=0;i<P;i++)if(plans[i].l>=0)state[i]=cycle[plans[i].h].u;
 for(int t=T;t>=1;t--){parents.get(t-1,pred.data());for(int i=0;i<P;i++)if(plans[i].l>=t){int pr=pred[state[i]];init[i].push_back(recover(g,pr,state[i]));state[i]=pr;}}
 for(int i=0;i<P;i++)if(plans[i].l>=0){auto x=left.trace(g.state[state[i]]);reverse(init[i].begin(),init[i].end());x.insert(x.end(),init[i].begin(),init[i].end());init[i].swap(x);auto h=plans[i].h;state[i]=cycle[h].u;for(int j=0;j<P;j++){auto t=cycle[(h+j)%P];period[i].push_back({t.ends,t.starts});}}
 for(int t=T;t>=1;t--){values.get(t,r.data());values.get(t-1,w.data());for(int i=0;i<P;i++)if(plans[i].r>=t){int u=state[i];bool found=false;for(uint32_t z=g.of[u];z<g.of[u+1];z++){uint32_t ar=g.arc[z];int v=ar>>4;if(w[v]+int(ar&15)==r[u]){tail[i].push_back(recover(g,u,v));state[i]=v;found=true;break;}}assert(found);}}
 string out=argv[5];ofstream geo(out+"_edges.json"),masks(out+"_masks.json");geo<<"{";masks<<"{";bool first=true;
 for(int i=0;i<P;i++){
  auto [l,r,h]=plans[i];if(l<0){cout<<"missing "<<i<<endl;continue;}right[i]=left.trace(cap(g.state[state[i]]).initial);auto x=init[i];for(int j=0;j<repeat;j++)x.insert(x.end(),period[i].begin(),period[i].end());x.insert(x.end(),tail[i].begin(),tail[i].end());int n=2*k+l+r+P*repeat;auto es=mergecaps(x,right[i],n,k);assert(int(es.size())==target(n));
  geo<<(first?"":",")<<"\""<<n<<"\":[";write_geometry(geo,es,n,k);geo<<"]";masks<<(first?"":",")<<"\""<<i<<"\":[";first=false;vector<Mask>*parts[]={&init[i],&period[i],&tail[i],&right[i]};for(int j=0;j<4;j++){masks<<(j?",[":"[");for(size_t z=0;z<parts[j]->size();z++){auto y=(*parts[j])[z];masks<<(z?",":"")<<"["<<y.ends<<","<<y.starts<<"]";}masks<<"]";}masks<<"]";cout<<"residue "<<i<<" base "<<2*k+l+r<<" entrance "<<l<<" exit "<<r<<" phase "<<h<<endl;
 }
 geo<<"}\n";masks<<"}\n";
}

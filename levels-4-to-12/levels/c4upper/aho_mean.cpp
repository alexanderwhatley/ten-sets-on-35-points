/* Exact physical graph avoiding finitely many column action words. */
#ifdef AHO_CORE
#define PHYSICAL_BLOCK_READER
#include "physical_blocks.cpp"
using AhoKey=U128;
#else
#define main build_graph_main
#include "physical_compact.cpp"
#undef main
using AhoKey=U64;
#endif
#include <sstream>
#include <set>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
template<class X>struct View{int fd;size_t n;const X*x;explicit View(string s){fd=open(s.c_str(),O_RDONLY);assert(fd>=0);struct stat q;assert(!fstat(fd,&q));n=q.st_size/sizeof(X);x=(X*)mmap(nullptr,q.st_size,PROT_READ,MAP_SHARED,fd,0);assert(x!=MAP_FAILED);}~View(){munmap((void*)x,n*sizeof(X));close(fd);}const X&operator[](size_t i)const{return x[i];}};
#ifdef AHO_CORE
// The base core graph is read in source order, so a single decoded block suffices.
using AhoOffset=uint64_t;
struct AhoEdges{
 View<BlockInfo> blocks;View<char> zip;mutable vector<uint32_t> buf;
 ZSTD_DCtx *ctx;mutable int last=-1;size_t n;
 explicit AhoEdges(string file):blocks(file+".blocks"),zip(file+".zedges"),ctx(ZSTD_createDCtx()){
   auto&b=blocks[blocks.n-1];n=b.arc+b.words;
 }
 ~AhoEdges(){ZSTD_freeDCtx(ctx);}
 pair<const uint32_t*,const uint32_t*> row(int u,size_t l,size_t r)const{
   int z=u/blocks[0].count;auto&b=blocks[z];assert(b.vertex<=uint32_t(u)&&uint32_t(u)<b.vertex+b.count);
   if(last!=z){buf.resize(b.words);size_t bytes=ZSTD_decompressDCtx(ctx,buf.data(),4*buf.size(),zip.x+b.byte,b.bytes);
    assert(!ZSTD_isError(bytes)&&bytes==4*buf.size());partial_sum(buf.begin(),buf.end(),buf.begin());last=z;}
   return {buf.data()+(l-b.arc),buf.data()+(r-b.arc)};
 }
};
#else
using AhoOffset=uint32_t;
struct AhoEdges:View<uint32_t>{
 explicit AhoEdges(string file):View<uint32_t>(file+".edges"){}
 pair<const uint32_t*,const uint32_t*> row(int,size_t l,size_t r)const{return {x+l,x+r};}
};
#endif
struct Matcher{
 vector<vector<uint32_t>>prefix{{}};vector<vector<uint32_t>> words;map<uint32_t,int> sym;
 vector<vector<int>> tab;vector<uint32_t>firsts;
 explicit Matcher(string fn){ifstream f(fn);string line;while(getline(f,line)){istringstream s(line);vector<uint32_t>w;uint32_t x;
   while(s>>x){w.push_back(x);sym.emplace(x,0);}if(!w.empty())words.push_back(w);}
  set<vector<uint32_t>> unique;for(auto&w:words){firsts.push_back(w[0]);for(size_t i=1;i<w.size();i++)unique.insert({w.begin(),w.begin()+i});}
  sort(firsts.begin(),firsts.end());firsts.erase(std::unique(firsts.begin(),firsts.end()),firsts.end());
  for(auto&w:unique)prefix.push_back(w);
  int j=0;for(auto&[a,b]:sym)b=j++;
  tab.assign(prefix.size(),vector<int>(sym.size()));
  for(size_t h=0;h<prefix.size();h++)for(auto[a,t]:sym){
    auto v=prefix[h];v.push_back(a);auto suffix=[&](const auto&w){return w.size()<=v.size()&&equal(w.rbegin(),w.rend(),v.rbegin());};
    if(any_of(words.begin(),words.end(),suffix)){tab[h][t]=-1;continue;}
    int best=0;for(size_t q=1;q<prefix.size();q++)if(prefix[q].size()>prefix[best].size()&&suffix(prefix[q]))best=q;
    tab[h][t]=best;
  }
 }
 int step(int q,uint32_t x)const{auto f=sym.find(x);return f==sym.end()?0:tab[q][f->second];}
};
struct SourceIndex{
 const View<AhoKey>&st;vector<uint32_t>ht;size_t mask;
 explicit SourceIndex(const View<AhoKey>&s):st(s){size_t cap=1;while(cap<s.n*1.6)cap*=2;ht.assign(cap,0);mask=cap-1;
   for(uint32_t u=0;u<s.n;u++){size_t j=Hash<AhoKey>{}(s[u])&mask;while(ht[j])j=(j+1)&mask;ht[j]=u+1;}}
 uint32_t id(AhoKey x)const{size_t j=Hash<AhoKey>{}(x)&mask;while(ht[j]){auto u=ht[j]-1;if(st[u]==x)return u;j=(j+1)&mask;}assert(false);return 0;}
};
// Direct admission test for a prescribed single column. This suffices to
// identify all base rows that need rebuilding. Target keys need not be formed.
bool allowed(int k,AhoKey key,uint32_t token){
 uint16_t en=token>>16,sta=token&65535,a_mask=0;int a=0;
 for(int i=0;i<=k;i++){
  uint16_t col=(i==k?0:uint16_t((key>>T(i))&((1u<<(i+1))-1)));
  if(a)a_mask|=1<<i;else if(col&a_mask)return false;
  if((sta>>i)&1){if(!a || col&(1<<i) || col&a_mask)return false;a=0;}
  if((en>>i)&1){if(a || i==k)return false;a=1;}
 }
 return !a;
}
struct Prod{
 int k,n0,n;View<AhoKey>st;View<AhoOffset>off;AhoEdges ed;Matcher M;SourceIndex lookup;
 vector<int>patch;vector<uint32_t>raw;vector<size_t>poff;
 vector<pair<int,int>>extra;unordered_map<uint64_t,int>index;
 Prod(int kk,string file,string words):k(kk),st(file+".states"),off(file+(sizeof(AhoOffset)==4?".offsets":".offsets64")),ed(file),M(words),lookup(st){
  n0=st.n;patch.assign(n0,-1);size_t rem=0;
  for(int u=0;u<n0;u++){
    bool touch=false;for(uint32_t x:M.firsts)if(allowed(k,st[u],x)){touch=true;break;}
    if(!touch)continue;rem+=off[u+1]-off[u];make(u,u,0);
  }
  int changed=poff.size();
  for(size_t e=0;e<extra.size();e++){auto[u,q]=extra[e];make(n0+e,u,q);}
  poff.push_back(raw.size());n=n0+extra.size();
  cerr<<"patterns "<<M.words.size()<<" matcher "<<M.prefix.size()<<" changed base rows "<<changed<<" additional states "<<extra.size()
    <<" total states "<<n<<" arcs "<<ed.n-rem+raw.size()<<" overlay arcs "<<raw.size()<<"\n";
 }
 int intern(int u,int q){if(!q)return u;uint64_t token=(uint64_t(q)<<32)|u;
   auto[it,yes]=index.emplace(token,n0+extra.size());if(yes)extra.emplace_back(u,q);return it->second;}
 void make(int id,int base,int h){
   if(id>=int(patch.size()))patch.resize(id+1,-1);patch[id]=poff.size();poff.push_back(raw.size());
   vector<uint32_t>e;
   transitions(k,st[base],0,0,[&](AhoKey p,uint16_t end,uint16_t start){
      int q=M.step(h,(uint32_t(end)<<16)|start);if(q<0)return;
      uint32_t z=intern(lookup.id(p),q);e.push_back((z<<4)|popcount(end));});
   sort(e.begin(),e.end());for(size_t j=0;j<e.size();){size_t t=j+1;while(t<e.size()&&(e[t]>>4)==(e[j]>>4))t++;raw.push_back(e[t-1]);j=t;}
 }
 pair<const uint32_t*,const uint32_t*>row(int u)const{
    int id=patch[u];if(id==-1)return ed.row(u,off[u],off[u+1]);return {raw.data()+poff[id],raw.data()+poff[id+1]};
 }
 pair<int,int>state(int u)const{return u<n0?pair<int,int>{u,0}:extra[u-n0];}
 vector<int>pc(const vector<int>&dest,const vector<int>&rw,int p,int q){
  vector<int>seen(n,-1),best;int bp=p,bq=q;
  for(int s=0;s<n;s++)if(seen[s]==-1){int u=s;while(u>=0&&seen[u]==-1){seen[u]=s;u=dest[u];}
    if(u<0||seen[u]!=s)continue;vector<int>c;int a=u,sum=0;do{c.push_back(a);sum+=rw[a];a=dest[a];}while(a!=u);
    if(int64_t(sum)*bq>int64_t(bp)*c.size()){best=move(c);bp=sum;bq=best.size();}}
  return best;
 }
 // Emit an actual periodic action sequence as soon as an improving circuit appears.
 void witness(const string&file,const vector<int>&cycle,const vector<int>&chosen,int p,int q){
   ofstream data(file);data<<"{\"numerator\":"<<p<<",\"denominator\":"<<q<<",\"edges\":[";
   int sum=0;
   for(size_t i=0;i<cycle.size();i++){
     int u=cycle[i],v=cycle[(i+1)%cycle.size()],sc=chosen[u];auto [x,a]=state(u);auto[y,b]=state(v);int ends=-1,starts=-1;
     transitions(k,st[x],0,0,[&](AhoKey z,uint16_t e,uint16_t s){
       if(ends<0&&z==st[y]&&popcount(e)==sc&&M.step(a,(uint32_t(e)<<16)|s)==b){ends=e;starts=s;}
     });
     assert(ends>=0);sum+=sc;if(i)data<<",";data<<"["<<x<<","<<y<<","<<ends<<","<<starts<<"]";
   }
   data<<"]}\n";assert(int64_t(q)*sum==int64_t(p)*cycle.size());
 }
 void solve(int p,int q,string f){
  auto begun=chrono::steady_clock::now();vector<int>cy;
  while(true){vector<int>h(n),dest(n,-1),rw(n);int r=0;
   while(true){size_t ch=0;
    for(int u=n;u-->0;){auto[l,t]=row(u);int val=h[u],z=-1,sc=-1;
      for(auto it=l;it!=t;it++){int v=*it>>4,e=*it&15,x=h[v]+q*e-p;if(x>val){val=x;z=v;sc=e;}}
      if(z>=0){h[u]=val;dest[u]=z;rw[u]=sc;ch++;}}
    r++;if(!ch){
      for(int u=0;u<n;u++){auto[l,t]=row(u);for(auto it=l;it!=t;it++)assert(h[u]>=h[*it>>4]+q*int(*it&15)-p);}
      ofstream hp(f+"_potential.bin",ios::binary);for(int v:h){assert(0<=v&&v<65536);uint16_t x=v;hp.write((char*)&x,2);}
      if(cy.empty()){cout<<"certified upper "<<p<<"/"<<q<<" with no recorded lower; rerun from lower candidate\n";return;}
      ofstream j(f+"_cycle.json");j<<"{\"numerator\":"<<p<<",\"denominator\":"<<q<<",\"edges\":[";int sum=0;
      for(size_t a=0;a<cy.size();a++){
        int u=cy[a],v=cy[(a+1)%cy.size()],score=(h[u]-h[v]+p)/q,oe=-1,os=-1;
        auto[x,hs]=state(u);auto[y,ht]=state(v);
        transitions(k,st[x],0,0,[&](AhoKey s,uint16_t e,uint16_t z){if(oe<0&&s==st[y]&&popcount(e)==score&&M.step(hs,(uint32_t(e)<<16)|z)==ht){oe=e;os=z;}});
        assert(oe>=0&&h[u]==h[v]+q*score-p);sum+=score;if(a)j<<",";j<<"["<<x<<","<<y<<","<<oe<<","<<os<<"]";}
      j<<"]}\n";assert(int64_t(sum)*q==int64_t(p)*cy.size());
      cout<<"exact restricted mean "<<p<<"/"<<q<<" equality "<<sum<<"/"<<cy.size()<<" H0.."<<*max_element(h.begin(),h.end())
           <<" final iterations "<<r<<" seconds "<<chrono::duration<double>(chrono::steady_clock::now()-begun).count()<<endl;return;
    }
    auto c=pc(dest,rw,p,q);if(!c.empty()){int s=0;for(int u:c)s+=rw[u];int l=c.size(),d=gcd(s,l);p=s/d;q=l/d;cy=move(c);witness(f+"_improvement_"+to_string(p)+"_"+to_string(q)+".json",cy,rw,p,q);cerr<<"positive "<<p<<"/"<<q<<" at "<<r<<" sweeps\n";break;}
    if(r%20==0)cerr<<"candidate "<<p<<"/"<<q<<" pass "<<r<<" changes "<<ch<<"\n";
   }
  }
 }
};
#ifndef AHO_READER
int main(int argc,char**argv){if(argc!=7)return 2;Prod g(atoi(argv[1]),argv[2],argv[3]);g.solve(atoi(argv[4]),atoi(argv[5]),argv[6]);}

#endif

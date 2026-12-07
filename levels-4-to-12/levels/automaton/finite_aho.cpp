// Finite rank-ten upper with geometric nonrealizability filters. Initial and
// terminal k-column histories are unrestricted, so every straight input is admitted.
#define AHO_READER
#include "../c4upper/aho_mean.cpp"
#include <omp.h>
#include <zstd.h>
#include "finite_core_boundary.hpp"
int unrestricted(int n){int r=n%35;static constexpr uint64_t extra=(1ULL<<2)|(1ULL<<5)|(1ULL<<10)|(1ULL<<11)|(1ULL<<15)|(1ULL<<16)|(1ULL<<17)|(1ULL<<21)|(1ULL<<22)|(1ULL<<23)|(1ULL<<26)|(1ULL<<27)|(1ULL<<28)|(1ULL<<29)|(1ULL<<32)|(1ULL<<34);int d=4*(n==20)+3*(n==21)+(n==22||n==23||n==26||n==27||n==28||n==30||n==32||n==37||n==63||n==67);return 111*n/35-21+((extra>>r)&1)-d;}
int main(int argc,char**argv){
 if(argc<5)return 2;int k=10,lim=atoi(argv[3]),threads=atoi(argv[4]);omp_set_num_threads(threads);Prod g(k,argv[1],argv[2]);
 unordered_map<U64,int>last{{0,0}},next;for(int h=0;h<k;h++){next.clear();for(auto [s,value]:last)transitions(h,s,1,0,[&](U64 z,uint16_t end,uint16_t){int &slot=next[z];slot=max(slot,value+popcount(end));});last.swap(next);}
 vector<pair<int,int>> src;unordered_map<uint64_t,int>right;for(auto&[s,value]:last){src.push_back({g.lookup.id(s),value});uint64_t key=reverse_core(k,project(k,s));right[key]=max(right[key],value);}
 vector<Item>items;for(auto [s,w]:right)items.push_back({s,w});MaskTree tree(move(items));vector<int16_t>v(g.n),w(g.n);
 #pragma omp parallel for schedule(dynamic,256)
 for(int i=0;i<g.n0;i++)v[i]=k+tree.best(project(k,g.st[i]));
 for(int i=g.n0;i<g.n;i++)v[i]=v[g.state(i).first];cerr<<"finite right boundary complete"<<endl;
 vector<vector<char>> hist;vector<int>scores;unordered_map<uint64_t,int>prior;vector<int8_t>z(g.n),restore(g.n);vector<char>buf(ZSTD_compressBound(g.n));
 for(int m=0;m<=lim;m++){
  int best=-1;for(auto [u,s]:src)best=max(best,v[u]+s);int n=2*k+m,ub=unrestricted(n);assert(best<=ub);scores.push_back(best);cout<<n<<" "<<best<<" "<<ub<<" "<<ub-best<<endl;
  uint64_t h=14695981039346656037ULL;for(int i=0;i<g.n;i++){int d=v[i]-best;assert(-128<d&&d<128);z[i]=d;h^=uint8_t(d);h*=1099511628211ULL;}
  auto[it,fresh]=prior.emplace(h,m);if(!fresh){auto row=hist[it->second];assert(ZSTD_decompress(restore.data(),restore.size(),row.data(),row.size())==restore.size());if(z==restore){cout<<"exact-full-vector-shift "<<2*k+it->second<<" "<<2*k+m<<" "<<best-scores[it->second]<<endl;return 0;}}
  size_t bytes=ZSTD_compress(buf.data(),buf.size(),z.data(),z.size(),1);assert(!ZSTD_isError(bytes));hist.emplace_back(buf.begin(),buf.begin()+bytes);
  #pragma omp parallel for schedule(static)
  for(int u=0;u<g.n;u++){auto[beg,end]=g.row(u);int op=-1;for(auto it=beg;it<end;it++)op=max(op,v[*it>>4]+int(*it&15));w[u]=op;}v.swap(w);
 }return 1;
}

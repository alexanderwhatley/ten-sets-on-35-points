// Exact finite upper envelope on a first-row-projected physical graph with a
// forbidden substring automaton. Every finite straight history is admitted.
#define AHO_READER
#define AHO_CORE
#include "../c4upper/aho_mean.cpp"
#include <omp.h>
#include "finite_core_boundary.hpp"
struct Buf {ZSTD_DCtx*c=ZSTD_createDCtx();vector<uint32_t>e;~Buf(){ZSTD_freeDCtx(c);}};
void advance_core(Prod&g,const vector<int16_t>&v,vector<int16_t>&w,vector<Buf>&tmp){
  auto weight=[&](int u,const uint32_t*l,const uint32_t*r){int op=-1;for(;l<r;l++)op=max(op,v[*l>>4]+int(*l&15));w[u]=op;};
  #pragma omp parallel for schedule(dynamic,1)
  for(size_t b=0;b<g.ed.blocks.n;b++){
   auto&block=g.ed.blocks[b];auto&local=tmp[omp_get_thread_num()];local.e.resize(block.words);size_t n=ZSTD_decompressDCtx(local.c,local.e.data(),block.words*4UL,g.ed.zip.x+block.byte,block.bytes);assert(n==block.words*4UL);partial_sum(local.e.begin(),local.e.end(),local.e.begin());
   for(uint32_t u=block.vertex;u<block.vertex+block.count;u++){
    int patch=g.patch[u];if(patch<0){weight(u,local.e.data()+(g.off[u]-block.arc),local.e.data()+(g.off[u+1]-block.arc));}else weight(u,g.raw.data()+g.poff[patch],g.raw.data()+g.poff[patch+1]);
   }
  }
  for(int u=g.n0;u<g.n;u++){int p=g.patch[u];assert(p>=0);weight(u,g.raw.data()+g.poff[p],g.raw.data()+g.poff[p+1]);}
}
#ifndef FINITE_AHO_CORE_LIBRARY
int main(int argc,char**argv){
 if(argc<6)return 2;int k=atoi(argv[1]),limit=atoi(argv[4]),threads=atoi(argv[5]);assert(k==11);omp_set_num_threads(threads);Prod g(k,argv[2],argv[3]);vector<pair<uint32_t,int>>src;vector<int16_t>v(g.n),w(g.n);
 {auto left=initial<U128>(k);cerr<<"projected initial masks "<<left.size()<<endl;vector<Item>items;items.reserve(left.size());for(auto [s,h]:left)items.push_back({reverse_core(k,s),h});MaskTree tree(move(items));vector<uint64_t>keys(g.n0);for(int i=0;i<g.n0;i++){keys[i]=project(k,g.st[i]);auto it=left.find(keys[i]);if(it!=left.end())src.push_back({i,it->second});}assert(src.size()==left.size());
  #pragma omp parallel for schedule(dynamic,256)
  for(int i=0;i<g.n0;i++)v[i]=k+tree.best(keys[i]);
 }for(int i=g.n0;i<g.n;i++)v[i]=v[g.state(i).first];cerr<<"finite projected right cap complete"<<endl;
 vector<vector<char>>hist;vector<int>opt;unordered_map<uint64_t,int>prior;vector<int8_t>z(g.n),rest(g.n);vector<char>packed(ZSTD_compressBound(g.n));vector<Buf>tmp(threads);
 for(int m=0;m<=limit;m++){
  int sc=-1;for(auto [u,s]:src)sc=max(sc,v[u]+s);opt.push_back(sc);cout<<2*k+m<<" "<<sc<<endl;uint64_t h=14695981039346656037ULL;for(int i=0;i<g.n;i++){int val=v[i]-sc;assert(-128<val&&val<128);z[i]=val;h^=uint8_t(val);h*=1099511628211ULL;}
  auto[it,added]=prior.emplace(h,m);if(!added){auto&r=hist[it->second];assert(ZSTD_decompress(rest.data(),rest.size(),r.data(),r.size())==rest.size());if(rest==z){cout<<"exact-full-vector-shift "<<2*k+it->second<<" "<<2*k+m<<" "<<sc-opt[it->second]<<endl;return 0;}}
  size_t size=ZSTD_compress(packed.data(),packed.size(),z.data(),z.size(),1);assert(!ZSTD_isError(size));hist.emplace_back(packed.begin(),packed.begin()+size);
  advance_core(g,v,w,tmp);v.swap(w);
 }return 1;
}

#endif

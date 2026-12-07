/* Large physical-label graph in compressed consecutive-vertex blocks. */
#define main previous_generator_main
#include "physical_compact.cpp"
#undef main
#include <zstd.h>
struct BlockInfo{uint64_t byte,arc;uint32_t vertex,count,words,bytes;};
static_assert(sizeof(BlockInfo)==32);
template<class K>struct Intern{
 vector<K> keys;vector<uint32_t> ht;size_t mask;
 explicit Intern(size_t expected){
  size_t cap=1;while(cap<expected*1.65)cap*=2;
  ht.assign(cap,0);mask=cap-1;keys.reserve(expected);
 }
 uint32_t id(K x){
  size_t h=Hash<K>{}(x)&mask;
  while(auto mark=ht[h]){
     uint32_t j=mark-1;if(keys[j]==x)return j;h=(h+1)&mask;
  }
  assert(keys.size()<ht.size()*0.85 && keys.size()<(1u<<28));uint32_t i=keys.size();
  keys.push_back(x);ht[h]=i+1;return i;
 }
};
struct Writer{
 string prefix;int stride;FILE*payload,*idx,*ofs;ZSTD_CCtx*cc;vector<uint32_t>raw;vector<char>zip;
 size_t arc=0,byte=0,words=0,firstVertex=0;
 Writer(string p,int block):prefix(p),stride(block),cc(ZSTD_createCCtx()){
  payload=fopen((p+".zedges").c_str(),"wb");idx=fopen((p+".blocks").c_str(),"wb");ofs=fopen((p+".offsets64").c_str(),"wb");
  assert(payload&&idx&&ofs);
 }
 void add(uint32_t u,const vector<uint32_t>&r,size_t n){
  uint64_t where=words;assert(fwrite(&where,8,1,ofs)==1);raw.insert(raw.end(),r.begin(),r.begin()+n);words+=n;
  if(u+1-firstVertex==size_t(stride))flush(u+1);
 }
 void flush(uint32_t nextVertex){
  if(nextVertex==firstVertex)return;
  uint32_t previous=0;for(auto&v:raw){uint32_t save=v;v-=previous;previous=save;}
  size_t total=raw.size()*4;zip.resize(ZSTD_compressBound(total));
  size_t n=ZSTD_compressCCtx(cc,zip.data(),zip.size(),raw.data(),total,1);
  assert(!ZSTD_isError(n) && raw.size()<UINT32_MAX && n<UINT32_MAX);assert(fwrite(zip.data(),1,n,payload)==n);
  BlockInfo b{byte,arc,(uint32_t)firstVertex,(uint32_t)(nextVertex-firstVertex),(uint32_t)raw.size(),(uint32_t)n};
  assert(fwrite(&b,sizeof(b),1,idx)==1);byte+=n;arc+=raw.size();firstVertex=nextVertex;raw.clear();
 }
 void finish(uint32_t n){flush(n);uint64_t total=words;assert(fwrite(&total,8,1,ofs)==1);fclose(ofs);fclose(idx);fclose(payload);ZSTD_freeCCtx(cc);}
};
template<class K>int compressed_graph(int k,string p,int block){
 auto started=chrono::steady_clock::now();vector<K> first{0};
 for(int j=0;j<k;j++){
  vector<K>next;unordered_map<K,uint8_t,Hash<K>> hit;
  for(K a:first)transitions(j,a,1,0,[&](K z,uint16_t,uint16_t){if(hit.emplace(z,1).second)next.push_back(z);});
  first.swap(next);
 }
 size_t expected=k==11?30000000:k==10?4250000:k==9?640000:k==8?100000:k==7?16500:20000;
 Intern<K> states(expected);for(K x:first)states.id(x);size_t initial=first.size();vector<K>().swap(first);
 Writer w(p,block);size_t rawCount=0;vector<uint32_t> local;
 for(uint32_t u=0;u<states.keys.size();u++){
  local.clear();transitions(k,states.keys[u],0,0,[&](K z,uint16_t ends,uint16_t){local.push_back((states.id(z)<<4)|popcount(ends));});
  rawCount+=local.size();sort(local.begin(),local.end());size_t n=0;
  for(size_t j=0;j<local.size();){size_t v=j+1;while(v<local.size() && (local[v]>>4)==(local[j]>>4))v++;
      local[n++]=local[v-1];j=v;}
  w.add(u,local,n);
  if(u&&u%500000==0)cerr<<"visited "<<u<<" / "<<states.keys.size()<<" raw "<<rawCount<<" compact "<<w.words
     <<" diskGB "<<w.byte/1e9<<" sec "<<chrono::duration<double>(chrono::steady_clock::now()-started).count()<<"\n";
 }
 uint32_t n=states.keys.size();w.finish(n);FILE* fs=fopen((p+".states").c_str(),"wb");assert(fs);
 assert(fwrite(states.keys.data(),sizeof(K),states.keys.size(),fs)==states.keys.size());fclose(fs);
 cout<<"k="<<k<<" full states "<<n<<" initial "<<initial<<" labeled "<<rawCount<<" compact "<<w.words
     <<" compressed bytes "<<w.byte<<" seconds "<<chrono::duration<double>(chrono::steady_clock::now()-started).count()<<endl;
 return 0;
}
#ifndef PHYSICAL_BLOCK_READER
int main(int argc,char**argv){if(argc!=4)return 2;int k=atoi(argv[1]);
 if(k<=10)return compressed_graph<U64>(k,argv[2],atoi(argv[3]));return compressed_graph<U128>(k,argv[2],atoi(argv[3]));}

#endif

/* Physical-label transfer with constant-time gain updates per fine cell.
   Graph files PREFIX.states, PREFIX.offsets, PREFIX.edges. For k<=10 a state
   is little-endian uint64 and offsets little-endian uint32. Each edge is
   (target << 4) | maximum reward. For k>=11 states and offsets double width. */
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
using namespace std;
using U64=uint64_t;using U128=unsigned __int128;
static int T(int i){return i*(i+1)/2;}
template<class K>struct Hash{
 size_t operator()(K x)const{
   U64 y=U64(x);if constexpr(sizeof(K)>8)y^=U64(x>>64)*0x9e3779b97f4a7c15ULL;
   y^=y>>30;y*=0xbf58476d1ce4e5b9ULL;y^=y>>27;y*=0x94d049bb133111ebULL;return y^(y>>31);
 }
};
template<class K,class Emit>struct Builder{
 int m,init,term,newm;uint16_t col[16]{};Emit&output;
 Builder(int mm,K key,int a,int b,Emit&e):m(mm),init(a),term(b),newm(m+a-b),output(e){
   assert(m<=14 && newm<=14 && T(max(m,newm))<=int(8*sizeof(K)));
   for(int i=0;i<m;i++)col[i]=uint16_t((key>>T(i))&((1U<<(i+1))-1)); // final gain column is zero
   nextgap(0,a,0,0,K(0),0,0);
 }
 // At an old fine cell with status a the new index is i+init-a. All
 // previously active fine cells use that same shift; inactive cells shift by init.
 bool cell(int i,int a,uint16_t&A,uint16_t&Z,K&key)const{
   const int bit=1<<i;
   if(a)A|=bit;else{if(col[i]&A)return false;Z|=bit;}
   unsigned gain=((unsigned(col[i]&A)<<init)>>1)|(unsigned(col[i]&Z)<<init);
   if(a)gain|=unsigned(Z)<<init; // a new-label gain from every earlier zero cell
   int d=i+init-a;assert(d>=0);
   if(d<newm){assert((gain>>(d+1))==0);key|=K(gain)<<T(d);}
   return true;
 }
 void advance(int i,int a,uint16_t A,uint16_t Z,K key,uint16_t en,uint16_t st){
   if(i==m){if(a==term)output(key,en,st);return;}
   nextgap(i+1,a,A,Z,key,en,st);
   if(!a)nextgap(i+1,1,A,Z,key,en|(1<<i),st);
 }
 void nextgap(int i,int a,uint16_t A,uint16_t Z,K key,uint16_t en,uint16_t st){
   if(!cell(i,a,A,Z,key))return;
   advance(i,a,A,Z,key,en,st);
   if(a && !(col[i]&(1<<i)) && cell(i,0,A,Z,key))advance(i,0,A,Z,key,en,st|(1<<i));
 }
};
template<class K,class F>void transitions(int m,K key,int a,int b,F&&f){Builder<K,F> build(m,key,a,b,f);}
template<class K>int build(int k,const string&prefix){
 auto start=chrono::steady_clock::now();vector<K> f{0};
 for(int j=0;j<k;j++){
   vector<K> next;unordered_map<K,char,Hash<K>> seen;
   for(K key:f)transitions(j,key,1,0,[&](K z,uint16_t,uint16_t){
      if(seen.emplace(z,1).second)next.push_back(z);});
   f.swap(next);
 }
 vector<K> states=f;unordered_map<K,uint32_t,Hash<K>> ids;
 size_t predict=1;for(int v=1;v<=k;v++)predict= size_t(1.5+predict*(v>=7?6.4:4.5));
 predict=min<size_t>(predict,k>=11?15000000:5000000);
 ids.reserve(max<size_t>(states.size()*2,predict));states.reserve(predict);
 for(uint32_t j=0;j<states.size();j++)ids.emplace(states[j],j);
 FILE* fe=fopen((prefix+".edges").c_str(),"wb");assert(fe);
 FILE* fo=fopen((prefix+(k<=10?".offsets":".offsets64")).c_str(),"wb");assert(fo);
 vector<uint32_t> out;size_t total=0,raw=0;
 auto writeoffset=[&](){if(k<=10){assert(total<=UINT32_MAX);uint32_t x=total;fwrite(&x,4,1,fo);}else{U64 x=total;fwrite(&x,8,1,fo);}};
 for(uint32_t u=0;u<states.size();u++){
   writeoffset();out.clear();
   transitions(k,states[u],0,0,[&](K z,uint16_t end,uint16_t){
      auto[it,ins]=ids.emplace(z,states.size());
      if(ins){assert(states.size()<(1u<<28));states.push_back(z);}
      out.push_back((it->second<<4)|popcount(end));
   });
   raw+=out.size();sort(out.begin(),out.end());
   size_t put=0;for(size_t j=0;j<out.size();){
      size_t v=j+1;while(v<out.size() && (out[v]>>4)==(out[j]>>4))v++;
      out[put++]=out[v-1];j=v;
   }
   size_t written=fwrite(out.data(),4,put,fe);assert(written==put);total+=put;
   if(u && u%200000==0)cerr<<"visited "<<u<<" of "<<states.size()<<" labeled "<<raw<<" compact "<<total<<" sec "
     <<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<"\n";
 }
 writeoffset();fclose(fe);fclose(fo);
 FILE*fs=fopen((prefix+".states").c_str(),"wb");assert(fs);assert(fwrite(states.data(),sizeof(K),states.size(),fs)==states.size());fclose(fs);
 cout<<"k "<<k<<" states "<<states.size()<<" initial "<<f.size()<<" labeled "<<raw<<" compact "<<total
     <<" seconds "<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<endl;
 return 0;
}
int main(int argc,char**argv){if(argc!=3)return 2;int k=atoi(argv[1]);assert(k>=1&&k<=14);
 if(k<=10)return build<U64>(k,argv[2]);return build<U128>(k,argv[2]);}

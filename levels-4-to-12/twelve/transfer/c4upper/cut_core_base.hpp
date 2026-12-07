/* Distributed-by-block exact Bellman cycle-mean certificate. */
#define PHYSICAL_BLOCK_READER
#include "../c4upper/physical_blocks.cpp"
#include <omp.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
template<class K>K cut_state_key(int k,K key){
#ifdef QUOTIENT_KEYS
 K out=0;unsigned col[17]{};
 for(int j=1;j<k;j++){
  unsigned mask=unsigned(key>>T(j))&((1u<<(j+1))-2);
  for(int h=j;h>=1;h--)if(mask&(1u<<h)){if(h<j)mask|=col[h];mask|=col[h-1];}
  col[j]=mask;out|=K(mask)<<T(j);
 }return out;
#else
 return key;
#endif
}
template<class X>struct View{
 int fd;size_t n;X*p;
 explicit View(string f){fd=open(f.c_str(),O_RDONLY);assert(fd>=0);struct stat st{};assert(fstat(fd,&st)==0&&st.st_size%sizeof(X)==0);
 n=st.st_size/sizeof(X);p=(X*)mmap(nullptr,st.st_size,PROT_READ,MAP_SHARED,fd,0);assert(p!=MAP_FAILED);}
 ~View(){munmap(p,n*sizeof(X));close(fd);}const X&operator[](size_t i)const{return p[i];}
};
struct Temp{ZSTD_DCtx* z;vector<uint32_t>x;Temp():z(ZSTD_createDCtx()){}~Temp(){ZSTD_freeDCtx(z);}};
template<class K>struct ComGraph{
 int k,n;View<K> states;View<uint64_t> offset;View<BlockInfo> blocks;View<char>zip;vector<Temp>temp;
 ComGraph(int rank,string pref,int workers):k(rank),states(pref+".states"),offset(pref+".offsets64"),blocks(pref+".blocks"),zip(pref+".zedges"),temp(workers){
   n=states.n;assert(offset.n==size_t(n+1)&&blocks.n>0);auto&last=blocks[blocks.n-1];
   assert(last.arc+last.words==offset[n]&&last.byte+last.bytes==zip.n&&last.vertex+last.count==uint32_t(n));
   cerr<<"k="<<k<<" physical states "<<n<<" compact arcs "<<offset[n]<<" compressedGB "<<zip.n/1e9<<" workers "<<workers<<"\n";
 }
 const uint32_t* read(size_t s){
   auto&b=blocks[s];auto&t=temp[omp_get_thread_num()];t.x.resize(b.words);
   size_t got=ZSTD_decompressDCtx(t.z,t.x.data(),size_t(b.words)*4,zip.p+b.byte,b.bytes);
   assert(!ZSTD_isError(got)&&got==size_t(b.words)*4);
   uint32_t prev=0;for(auto&r:t.x){prev+=r;r=prev;}return t.x.data();
 }
 void write_policy_cycle(const vector<int>&cy,const vector<uint32_t>&policy,int p,int q,string name){
   ofstream out(name);
   out<<"{\"numerator\":"<<p<<",\"denominator\":"<<q<<",\"edges\":[";
   int sum=0;
   for(size_t i=0;i<cy.size();i++){
    int u=cy[i],v=cy[(i+1)%cy.size()],need=policy[u]&15,en=-1,st=-1;
    transitions(k,states[u],0,0,[&](K nk,uint16_t e,uint16_t s){if(en<0&&cut_state_key(k,nk)==states[v]&&popcount(e)==need){en=e;st=s;}});
    assert(en>=0);sum+=need;
    out<<(i?",":"")<<"["<<u<<","<<v<<","<<en<<","<<st<<"]";
   }
   assert((long long)sum*q==(long long)p*cy.size());out<<"]}\n";
 }
};

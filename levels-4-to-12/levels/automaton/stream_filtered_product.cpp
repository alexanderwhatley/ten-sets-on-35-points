// Compress the exact word-avoiding transfer once. Further max-plus iterations
// need no physical-state or matcher hash tables, only the current two rows.
#define FINITE_AHO_CORE_LIBRARY
#include "finite_aho_core.cpp"
#include <cstring>
#include <filesystem>
struct Header{uint32_t first,count,words,bytes;uint64_t pos;};
void build(int k,string source,string words,string pack){
 Prod g(k,source,words);ofstream out(pack+".bin.tmp",ios::binary);vector<Header>idx;
 uint64_t pos=0,total=0;vector<uint32_t>data;vector<uint16_t>rows;vector<char>z;vector<char>buf;uint32_t chunk=1024;
 for(int a=0;a<g.n;a+=chunk){
  int h=min(g.n,a+(int)chunk);rows.clear();data.clear();uint32_t last=0;
  for(int i=a;i<h;i++){auto[l,r]=g.row(i);assert(r-l<65536);rows.push_back(r-l);for(;l<r;l++){uint32_t p=*l;data.push_back(p-last);last=p;}}
  size_t len=rows.size()*2+data.size()*4;buf.resize(len);memcpy(buf.data(),rows.data(),rows.size()*2);memcpy(buf.data()+rows.size()*2,data.data(),data.size()*4);z.resize(ZSTD_compressBound(len));size_t n=ZSTD_compress(z.data(),z.size(),buf.data(),len,1);assert(!ZSTD_isError(n));out.write(z.data(),n);assert(out);idx.push_back({uint32_t(a),uint32_t(h-a),uint32_t(data.size()),uint32_t(n),pos});pos+=n;total+=data.size();
 }
 out.close();ofstream ix(pack+".idx.tmp",ios::binary);ix.write((char*)idx.data(),idx.size()*sizeof(Header));ix.close();g.raw.clear();g.raw.shrink_to_fit();g.patch.clear();g.patch.shrink_to_fit();g.lookup.ht.clear();g.lookup.ht.shrink_to_fit();auto src=initial<U128>(k);ofstream start(pack+".src.tmp",ios::binary);
 for(int i=0;i<g.n0;i++){auto h=src.find(project(k,g.st[i]));if(h!=src.end()){uint32_t tag=(i<<6)|h->second;start.write((char*)&tag,4);}}start.close();for(auto ext:{"idx","src","bin"})filesystem::rename(pack+"."+ext+".tmp",pack+"."+ext);cout<<"compressed "<<g.n<<" states "<<total<<" max-reward arcs in "<<idx.size()<<" blocks and "<<pos<<" bytes"<<endl;
}
struct CP{
 string fd;size_t n;vector<char>b;CP(string p,size_t s):fd(move(p)),n(s),b(ZSTD_compressBound(n)){}
 string path(int m){return fd+"/"+to_string(m)+".zst";}
 bool read(int m,vector<int8_t>&v,int&sc,uint64_t&h){FILE*f=fopen(path(m).c_str(),"rb");if(!f)return false;uint32_t size;assert(fread(&sc,4,1,f)&&fread(&h,8,1,f)&&fread(&size,4,1,f)&&fread(b.data(),1,size,f)==size);fclose(f);assert(ZSTD_decompress(v.data(),n,b.data(),size)==n);return true;}
 void put(int m,const vector<int8_t>&v,int sc,uint64_t h){uint32_t size=ZSTD_compress(b.data(),b.size(),v.data(),n,1);assert(!ZSTD_isError(size));auto dest=path(m);FILE*f=fopen((dest+".tmp").c_str(),"wb");assert(f);assert(fwrite(&sc,4,1,f)&&fwrite(&h,8,1,f)&&fwrite(&size,4,1,f)&&fwrite(b.data(),1,size,f)==size);fclose(f);filesystem::rename(dest+".tmp",dest);}
};
struct Local{ZSTD_DCtx*ctx=ZSTD_createDCtx();vector<char>data,zip;~Local(){ZSTD_freeDCtx(ctx);}};
void solve(int k,string pack,string cache,int maxn,int threads){
 View<Header>idx(pack+".idx");View<uint32_t>src(pack+".src");auto&last=idx[idx.n-1];int N=last.first+last.count;int fd=open((pack+".bin").c_str(),O_RDONLY);assert(fd>=0);CP cp(cache,N);vector<int8_t>v(N),w(N),ret(N);int sc=0;uint64_t h=0;unordered_map<uint64_t,int>done;omp_set_num_threads(threads);vector<Local>local(threads);bool resumed=true;
 for(int m=0;2*k+m<=maxn;m++){
   if(resumed&&cp.read(m,v,sc,h)){}
   else{
    resumed=false;assert(m);
    #pragma omp parallel for schedule(dynamic,3)
    for(size_t b=0;b<idx.n;b++){
     auto&l=local[omp_get_thread_num()];auto&row=idx[b];size_t rawsize=row.count*2+row.words*4;l.data.resize(rawsize);l.zip.resize(row.bytes);assert(pread(fd,l.zip.data(),row.bytes,row.pos)==row.bytes);assert(ZSTD_decompressDCtx(l.ctx,l.data.data(),rawsize,l.zip.data(),row.bytes)==rawsize);auto*length=(uint16_t*)l.data.data();auto*e=(uint32_t*)(l.data.data()+row.count*2);partial_sum(e,e+row.words,e);for(uint32_t j=0;j<row.count;j++){int best=-126;auto*end=e+length[j];for(;e<end;e++)best=max(best,int(v[*e>>4])+int(*e&15));assert(best>-126&&best<127);w[row.first+j]=best;}
    }
    int dx=-128;for(size_t i=0;i<src.n;i++){uint32_t a=src[i];dx=max(dx,int(w[a>>6])+int(a&63));}assert(dx>=0&&dx<=10);sc+=dx;h=14695981039346656037ULL;for(int u=0;u<N;u++){int z=w[u]-dx;assert(z>-128&&z<128);v[u]=z;h^=uint8_t(z);h*=1099511628211ULL;}cp.put(m,v,sc,h);
   }
   cout<<2*k+m<<" "<<sc<<endl;auto[it,newh]=done.emplace(h,m);if(!newh){int prev=0;uint64_t oldh=0;assert(cp.read(it->second,ret,prev,oldh)&&h==oldh);if(ret==v){cout<<"exact-full-vector-shift "<<2*k+it->second<<" "<<2*k+m<<" "<<sc-prev<<endl;return;}}
 }
}
int main(int ac,char**av){if(ac!=6&&ac!=7)return 2;string op=av[1];if(op=="build")build(atoi(av[2]),av[3],av[4],av[5]);else if(op=="solve"&&ac==7)solve(atoi(av[2]),av[3],av[4],atoi(av[5]),atoi(av[6]));else return 2;}

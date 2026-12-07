// Small-memory exact finite envelope. Each integer row is independently
// checkpointed before advancing, allowing reliable restarts on a shared host.
#define FINITE_AHO_CORE_LIBRARY
#include "finite_aho_core.cpp"
struct Cache {
 string folder;size_t width;vector<char>buf;
 Cache(string p,size_t w):folder(move(p)),width(w),buf(ZSTD_compressBound(w)){filesystem::create_directories(folder);}
 string file(int m){return folder+"/"+to_string(m)+".zst";}
 bool read(int m,vector<int8_t>&v,int&score,uint64_t&hash){FILE*f=fopen(file(m).c_str(),"rb");if(!f)return false;uint32_t n;assert(fread(&score,4,1,f)==1&&fread(&hash,8,1,f)==1&&fread(&n,4,1,f)==1&&n<=buf.size()&&fread(buf.data(),1,n,f)==n);fclose(f);assert(ZSTD_decompress(v.data(),width,buf.data(),n)==width);return true;}
 void put(int m,const vector<int8_t>&v,int score,uint64_t hash){uint32_t n=ZSTD_compress(buf.data(),buf.size(),v.data(),width,1);assert(!ZSTD_isError(n));string dst=file(m);FILE*f=fopen((dst+".part").c_str(),"wb");assert(f&&fwrite(&score,4,1,f)==1&&fwrite(&hash,8,1,f)==1&&fwrite(&n,4,1,f)==1&&fwrite(buf.data(),1,n,f)==n);fclose(f);filesystem::rename(dst+".part",dst);}
};
int main(int argc,char**argv){
 if(argc<7)return 2;int k=atoi(argv[1]),max_n=atoi(argv[4]),nt=atoi(argv[5]);assert(k==10||k==11);omp_set_num_threads(nt);Prod g(k,argv[2],argv[3]);Cache cache(argv[6],g.n);string mark=cache.folder+"/identity";ifstream iw(argv[3]);string identity((istreambuf_iterator<char>(iw)),{});identity+=to_string(k)+" "+to_string(g.n)+" "+to_string(g.n0)+"\n";if(filesystem::exists(mark)){ifstream f(mark);string old((istreambuf_iterator<char>(f)),{});assert(old==identity);}else{ofstream f(mark);f<<identity;}
 auto pre=initial<U128>(k);U128 first=0;for(int j=0;j<k;j++)first|=U128(1)<<T(j);vector<pair<int,int>>starts;starts.reserve(pre.size());vector<int16_t>v(g.n),w(g.n);vector<int8_t>z(g.n),saved(g.n);int sc=0;uint64_t h=0;
 for(int i=0;i<g.n0;i++){auto it=pre.find(project(k,g.st[i]));if(it!=pre.end())starts.push_back({i,it->second});}assert(starts.size()==pre.size());
 if(!filesystem::exists(cache.file(0))){vector<Item>items;items.reserve(pre.size());for(auto[s,v]:pre)items.push_back({reverse_core(k,s),v});pre.clear();MaskTree ct(move(items));
  #pragma omp parallel for schedule(dynamic,256)
  for(int u=0;u<g.n0;u++)v[u]=k+ct.best(project(k,g.st[u]));for(int u=g.n0;u<g.n;u++)v[u]=v[g.state(u).first];}pre.clear();pre.rehash(0);
 vector<Buf>tmp(nt);unordered_map<uint64_t,int>hashes;vector<int>opt;bool fresh=false;
 for(int m=0;2*k+m<=max_n;m++){
  bool resumed=!fresh&&cache.read(m,z,sc,h);if(resumed){for(int u=0;u<g.n;u++)v[u]=sc+z[u];}
  else{if(m){advance_core(g,v,w,tmp);v.swap(w);}fresh=true;sc=-1;for(auto[u,s]:starts)sc=max(sc,v[u]+s);h=14695981039346656037ULL;for(int i=0;i<g.n;i++){int d=v[i]-sc;assert(-128<d&&d<128);z[i]=d;h^=uint8_t(d);h*=1099511628211ULL;}cache.put(m,z,sc,h);}
  cout<<2*k+m<<" "<<sc<<endl;opt.push_back(sc);auto[it,yes]=hashes.emplace(h,m);if(!yes){int old;uint64_t hh;assert(cache.read(it->second,saved,old,hh)&&hh==h);if(saved==z){cout<<"exact-full-vector-shift "<<2*k+it->second<<" "<<2*k+m<<" "<<sc-old<<endl;return 0;}}
 }
 return 0;
}

/* Integer potential and annotated equal-density cycle for the compact graph. */
#define main make_physical_graph_main
#include "physical_compact.cpp"
#undef main
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
template<class X>struct Mapped{
 int fd;size_t n;X*data;
 explicit Mapped(string f){fd=open(f.c_str(),O_RDONLY);assert(fd>=0);struct stat s{};assert(fstat(fd,&s)==0);
  assert(s.st_size%sizeof(X)==0);n=s.st_size/sizeof(X);
  data=(X*)mmap(nullptr,s.st_size,PROT_READ,MAP_SHARED,fd,0);assert(data!=MAP_FAILED);}
 ~Mapped(){munmap(data,n*sizeof(X));close(fd);}
 const X&operator[](size_t i)const{return data[i];}
};
template<class K,class Offset>struct Packed{
 int k,n;Mapped<K> st;Mapped<Offset> offset;Mapped<uint32_t> edge;
 Packed(int rank,string name):k(rank),st(name+".states"),offset(name+(sizeof(Offset)==4?".offsets":".offsets64")),edge(name+".edges"){
  n=st.n;assert(offset.n==st.n+1 && offset[0]==0 && offset[n]==edge.n);
  cerr<<"packed k="<<k<<" nstates="<<n<<" edges="<<edge.n<<"\n";
 }
 vector<int> positive(const vector<int>&succ,const vector<int>&rw,int p,int q)const{
  vector<int>seen(n,-1);vector<int>best;int bp=p,bq=q;
  for(int a=0;a<n;a++)if(seen[a]==-1){
   int u=a;while(u>=0 && seen[u]==-1){seen[u]=a;u=succ[u];}
   if(u<0 || seen[u]!=a)continue;
   vector<int>cy;int t=0,v=u;
   do{cy.push_back(v);t+=rw[v];v=succ[v];}while(v!=u);
   if(int64_t(t)*bq>int64_t(bp)*int(cy.size())){best=move(cy);bp=t;bq=best.size();}
  }return best;
 }
 vector<int> tight(const vector<int>&v,int p,int q)const{
  vector<uint8_t>col(n);vector<int>stack;vector<Offset>at(n);
  for(int a=0;a<n;a++)if(!col[a]){
   stack.push_back(a);col[a]=1;at[a]=offset[a];
   while(!stack.empty()){
    int u=stack.back();if(at[u]==offset[u+1]){stack.pop_back();col[u]=2;continue;}
    uint32_t e=edge[at[u]++];int z=e>>4;
    if(col[z]==2||v[u]!=v[z]+q*int(e&15)-p)continue;
    if(col[z]==0){stack.push_back(z);col[z]=1;at[z]=offset[z];continue;}
    auto j=find(stack.begin(),stack.end(),z);assert(j!=stack.end());
    return vector<int>(j,stack.end());
   }
  }return {};
 }
 void solve(int p,int q,string out){
  auto begin=chrono::steady_clock::now();
  while(true){
   vector<int>v(n,0),succ(n,-1),rw(n,-1);int iter=0;
   while(true){
    size_t changed=0;
    for(int u=n;u-->0;){
      int x=v[u],z=-1,te=-1;for(Offset j=offset[u];j<offset[u+1];j++){
        uint32_t e=edge[j];int target=e>>4,sc=e&15,b=v[target]+q*sc-p;
        if(x<b){x=b;z=target;te=sc;}
      }
      if(z>=0){v[u]=x;succ[u]=z;rw[u]=te;changed++;}
    }
    iter++;
    if(!changed){
      for(int u=0;u<n;u++)for(Offset j=offset[u];j<offset[u+1];j++){
        uint32_t e=edge[j];assert(v[u]>=v[e>>4]+q*int(e&15)-p);
      }
      auto cy=tight(v,p,q);
      if(cy.empty()){cout<<"certified upper only "<<p<<"/"<<q<<endl;return;}
      int sum=0;ofstream f(out+"_cycle.json");
      f<<"{\"numerator\":"<<p<<",\"denominator\":"<<q<<",\"edges\":[";
      for(size_t zz=0;zz<cy.size();zz++){
       int u=cy[zz],z=cy[(zz+1)%cy.size()],req=(p+v[u]-v[z])/q,l=-1,h=-1;
       transitions(k,st[u],0,0,[&](K nk,uint16_t e,uint16_t s){if(l<0 && nk==st[z] && popcount(e)==req){l=e;h=s;}});
       assert(l>=0 && h>=0);sum+=req;if(zz)f<<",";
       f<<"["<<u<<","<<z<<","<<l<<","<<h<<"]";
      }
      f<<"]}\n";assert(int64_t(sum)*q==int64_t(p)*int(cy.size()));
      int maxv=*max_element(v.begin(),v.end());assert(maxv<65536);
      ofstream fp(out+"_potential.bin",ios::binary);
      for(auto x:v){uint16_t y=x;fp.write((char*)&y,2);}
      cout<<"exact k="<<k<<" "<<p<<"/"<<q<<" tight "<<sum<<"/"<<cy.size()<<" H0.."<<maxv
       <<" after "<<iter<<" final sweeps "<<chrono::duration<double>(chrono::steady_clock::now()-begin).count()<<"s"<<endl;
      return;
    }
    auto c=positive(succ,rw,p,q);if(!c.empty()){
       int r=0;for(int u:c)r+=rw[u];int l=c.size(),d=gcd(l,r);p=r/d;q=l/d;
       cerr<<"positive -> "<<p<<"/"<<q<<" in "<<iter<<" sweeps\n";break;
    }
    if(iter%20==0)cerr<<"trial "<<p<<"/"<<q<<" iter "<<iter<<" raised "<<changed<<" elapsed "
      <<chrono::duration<double>(chrono::steady_clock::now()-begin).count()<<"s\n";
    assert(iter<=n+1);
   }
  }
 }
};
int main(int argc,char**argv){if(argc!=6)return 2;int rank=atoi(argv[1]);
 if(rank<=10){Packed<U64,uint32_t>g(rank,argv[2]);g.solve(atoi(argv[3]),atoi(argv[4]),argv[5]);}
 else{Packed<U128,U64>g(rank,argv[2]);g.solve(atoi(argv[3]),atoi(argv[4]),argv[5]);}}

// A left-to-right physical-label transfer for complete monotone strongly
// separated paths. No rerouting of the original event labels is used.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <deque>
#include <limits>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
using namespace std;
using U=uint64_t;
int tri[13][13];
struct Move{U state;uint16_t ends,starts;uint8_t score;};
struct Cell{uint8_t old,now,active;};
struct Builder{
 int m,terminal;U state;vector<Move> out;Cell cells[26];int ncell=0;bool gain[13][13]{};
 void done(int now,int last,uint16_t ends,uint16_t starts){
  if(last!=terminal)return;
  U next=0;
  for(int i=0;i<ncell;i++)for(int j=i;j<ncell;j++){
   auto a=cells[i],b=cells[j];bool g=gain[a.old][b.old];if(g&&a.active&&!b.active)return;
   if(g||(!a.active&&b.active))next|=U(1)<<tri[a.now][b.now];
  }
  out.push_back({next,ends,starts,(uint8_t)popcount(ends)});
 }
 void process(int i,int now,int active,uint16_t ends,uint16_t starts){
  for(int drop=0;drop<=int(active&&!gain[i][i]);drop++){
   int oldn=ncell;int a=active;int n=now;uint16_t st=starts;
   cells[ncell++]={(uint8_t)i,(uint8_t)n,(uint8_t)a};
   if(drop){a=0;st|=1<<i;n++;cells[ncell++]={(uint8_t)i,(uint8_t)n,0};}
   if(i==m){done(n,a,ends,st);}
   else{
    process(i+1,n+1,a,ends,st); // pending exchange continues past this label
    if(!a)process(i+1,n,1,ends|(1<<i),st); // pending exchange ends here
   }
   ncell=oldn;
  }
 }
 Builder(int m_,U s,int init,int term):m(m_),terminal(term),state(s){
  for(int i=0;i<=m;i++)for(int j=i;j<=m;j++)gain[i][j]=state>>tri[i][j]&1;
  process(0,0,init,0,0);
 }
};
struct Value{long long total=0,count=0;int best=-1;};
using VMap=unordered_map<U,Value>;
VMap extend(const VMap&src,int m,int a,int b){
 VMap dst;for(auto &[s,value]:src){Builder row(m,s,a,b);
  for(auto e:row.out){auto&v=dst[e.state];v.total+=value.total;int h=value.best+e.score;
   if(h>v.best)v.best=h,v.count=value.count;else if(h==v.best)v.count+=value.count;}}
 return dst;
}
int based_size(int n,int k,int j){return min(j,k)-max(0,j-n+k);}
void finite(int n,int k){VMap dp;dp[0]={1,1,0};
 for(int v=0;v<n;v++)dp=extend(dp,based_size(n,k,v),v<k,v>=n-k);
 Value u; for(auto &[s,z]:dp){u.total+=z.total;if(z.best>u.best)u.best=z.best,u.count=z.count;else if(z.best==u.best)u.count+=z.count;}
 printf("n=%d k=%d total=%lld best=%d optimal=%lld\n",n,k,u.total,u.best,u.count);
}
void graph(int k,const string& file){VMap dp;dp[0]={1,1,0};for(int j=0;j<k;j++)dp=extend(dp,j,1,0);
 vector<U> states;unordered_map<U,int>ids;auto get=[&](U s){auto [it,ins]=ids.emplace(s,ids.size());if(ins)states.push_back(s);return it->second;};
 for(auto &[s,v]:dp)get(s);
 FILE*f=fopen(file.c_str(),"wb");struct Edge{uint32_t src,dst;uint16_t ends,starts;};long long sum=0;
 for(size_t i=0;i<states.size();i++){
  Builder b(k,states[i],0,0);for(auto e:b.out){int j=get(e.state);Edge row={(uint32_t)i,(uint32_t)j,e.ends,e.starts};fwrite(&row,sizeof(Edge),1,f);sum++;}
  if(i&&i%50000==0){fprintf(stderr,"visited %zu of %zu, edges %lld\n",i,states.size(),sum);fflush(stderr);}
 }
 fclose(f);auto sf=fopen((file+".states").c_str(),"wb");fwrite(states.data(),sizeof(U),states.size(),sf);fclose(sf);
 printf("k=%d states=%zu edges=%lld boundary=%zu\n",k,states.size(),sum,dp.size());
}
int main(int argc,char**argv){int ct=0;for(int j=0;j<13;j++)for(int i=0;i<=j;i++)tri[i][j]=ct++;
 if(argc<4)return 1;int k=atoi(argv[2]);assert((k+1)*(k+2)/2<=64);
 if(string(argv[1])=="finite"){for(int i=3;i<argc;i++)finite(atoi(argv[i]),k);}else graph(k,argv[3]);
}

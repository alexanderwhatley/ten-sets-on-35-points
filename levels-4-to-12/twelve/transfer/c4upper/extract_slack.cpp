#include "cut_core_base.hpp"
#include <unordered_set>
template<class K>int extract(int k,string pref,string potential,int p,int q,string dir,int th,int max_slack){
 omp_set_num_threads(th);ComGraph<K>g(k,pref,th);View<uint16_t>h(potential);int n=g.n;assert(h.n==size_t(n));filesystem::create_directories(dir);
 vector<uint32_t>off(n+1);vector<vector<uint32_t>>by(g.blocks.n);uint64_t tight=0;
 #pragma omp parallel for schedule(dynamic,3) reduction(+:tight)
 for(size_t bi=0;bi<g.blocks.n;bi++){auto&b=g.blocks[bi];auto*ed=g.read(bi);auto&out=by[bi];
  for(int u=b.vertex;u<int(b.vertex+b.count);u++){size_t prev=out.size();
   for(size_t j=g.offset[u]-b.arc;j<g.offset[u+1]-b.arc;j++){uint32_t e=ed[j];int v=e>>4,sl=int(h[u])-h[v]+p-q*int(e&15);assert(sl>=0);if(sl<=max_slack)out.push_back(v);}
   off[u+1]=out.size()-prev;
  }tight+=out.size();}
 assert(tight<UINT32_MAX);partial_sum(off.begin(),off.end(),off.begin());vector<uint32_t>edges(tight);
 for(size_t bi=0;bi<g.blocks.n;bi++){copy(by[bi].begin(),by[bi].end(),edges.begin()+off[g.blocks[bi].vertex]);vector<uint32_t>().swap(by[bi]);}
 cerr<<"all "<<g.offset[n]<<" inequalities verified, retained pairs "<<tight<<endl;
 vector<uint8_t>alive(n,1),incoming(n);vector<int>live(n);iota(live.begin(),live.end(),0);
 for(;;){vector<int>has;has.reserve(live.size());for(int u:live)incoming[u]=0;
  for(int u:live){bool ok=false;for(size_t j=off[u];j<off[u+1];j++){int v=edges[j];if(alive[v]){incoming[v]=1;ok=true;}}if(ok)has.push_back(u);}
  for(int u:live)alive[u]=0;vector<int>next;for(int u:has)if(incoming[u]){alive[u]=1;next.push_back(u);}bool stop=next.size()==live.size();live.swap(next);if(stop)break;
 }
 unordered_map<int,vector<int>>a,r;for(int u:live)for(size_t j=off[u];j<off[u+1];j++){int v=edges[j];if(alive[v]){a[u].push_back(v);r[v].push_back(u);}}
 vector<uint32_t>().swap(edges);vector<uint32_t>().swap(off);vector<uint8_t>().swap(alive);vector<uint8_t>().swap(incoming);
 unordered_set<int>seen;vector<int>post;for(int u:live)if(seen.insert(u).second){vector<pair<int,int>>s{{u,0}};
  while(!s.empty()){auto&[z,i]=s.back();if(i==int(a[z].size())){post.push_back(z);s.pop_back();continue;}int v=a[z][i++];if(seen.insert(v).second)s.emplace_back(v,0);}}
 unordered_map<int,int>component;vector<vector<int>>cc;for(auto it=post.rbegin();it!=post.rend();it++){int u=*it;if(component.count(u))continue;
  vector<int>block{u};component[u]=u;for(size_t j=0;j<block.size();j++)for(int v:r[block[j]])if(component.emplace(v,u).second)block.push_back(v);
  if(block.size()>1||find(a[u].begin(),a[u].end(),u)!=a[u].end())cc.push_back(move(block));
 }
 ofstream tab(dir+"/tight_graph.tsv");size_t verts=0,arcs=0,labels=0;for(size_t j=0;j<cc.size();j++){
  string sub=dir+"/"+to_string(j);filesystem::create_directories(sub);ofstream part(sub+"/tight_graph.tsv");auto&b=cc[j];verts+=b.size();cerr<<"component "<<j<<" nodes "<<b.size()<<endl;
  for(int u:b){unordered_map<K,int,Hash<K>>wanted;for(int v:a[u])if(component[u]==component[v]){wanted[g.states[v]]=v;arcs++;}
   transitions(k,g.states[u],0,0,[&](K z,uint16_t en,uint16_t st){auto it=wanted.find(cut_state_key(k,z));if(it==wanted.end())return;int v=it->second;
    int defect=int(h[u])-h[v]+p-q*popcount(en);assert(defect>=0);if(defect>max_slack)return;part<<u<<" "<<v<<" "<<en<<" "<<st<<" "<<defect<<"\n";tab<<u<<" "<<v<<" "<<en<<" "<<st<<" "<<defect<<"\n";labels++;});
  }}
 cout<<"recurrent SCCs "<<cc.size()<<" states "<<verts<<" pairs "<<arcs<<" labeled actions "<<labels<<endl;return 0;
}
int main(int argc,char**argv){if(argc!=9)return 2;int k=atoi(argv[1]);if(k<=10)return extract<U64>(k,argv[2],argv[3],atoi(argv[4]),atoi(argv[5]),argv[6],atoi(argv[7]),atoi(argv[8]));
 return extract<U128>(k,argv[2],argv[3],atoi(argv[4]),atoi(argv[5]),argv[6],atoi(argv[7]),atoi(argv[8]));}

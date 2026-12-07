// Quotient an existing all-first-row core CSR by the labeled implication
// equivalence. Class IDs follow first appearance in the original state array.
#include "cut_core_base.hpp"
template<class K>K physical_closure(int k,K key){
 K out=0;unsigned col[17]{};for(int j=1;j<k;j++){
  unsigned mask=unsigned(key>>T(j))&((1u<<(j+1))-2);
  for(int h=j;h>=1;h--)if(mask&(1u<<h)){if(h<j)mask|=col[h];mask|=col[h-1];}
  col[j]=mask;out|=K(mask)<<T(j);
 }return out;
}
template<class K>int project(int k,string old,string out,int scale,int scancheck){
 auto begun=chrono::steady_clock::now();auto elapsed=[&](){return chrono::duration<double>(chrono::steady_clock::now()-begun).count();};
 ComGraph<K>g(k,old,1);size_t cap=1;while(cap<(size_t)scale)cap*=2;vector<uint32_t>ht(cap);
 vector<K>keys;keys.reserve(min<size_t>(cap*0.75,g.n));vector<uint32_t>mapping(g.n);vector<int>reps;reps.reserve(min<size_t>(cap*0.75,g.n));
 for(int u=0;u<g.n;u++){K z=physical_closure(k,g.states[u]);size_t i=Hash<K>{}(z)&(cap-1);
  while(ht[i]&&keys[ht[i]-1]!=z)i=(i+1)&(cap-1);
  if(!ht[i]){assert(keys.size()<cap*0.9);ht[i]=keys.size()+1;keys.push_back(z);reps.push_back(u);}
  mapping[u]=ht[i]-1;if(u%5000000==0&&u)cerr<<"mapped "<<u<<" classes "<<keys.size()<<" sec "<<elapsed()<<endl;
 }
 vector<uint32_t>().swap(ht);cout<<"classes "<<keys.size()<<" of "<<g.n<<" sec "<<elapsed()<<endl;
 {ofstream f(out+".map",ios::binary);f.write((char*)mapping.data(),4*mapping.size());assert(f);}
 {ofstream f(out+".states",ios::binary);f.write((char*)keys.data(),sizeof(K)*keys.size());assert(f);}
 vector<K>().swap(keys);Writer w(out,2048);vector<uint32_t>r;uint32_t qid=0;uint64_t raw=0,packed=0;
 for(size_t bi=0;bi<g.blocks.n;bi++){auto&b=g.blocks[bi];if(qid<reps.size()&&reps[qid]>=int(b.vertex+b.count))continue;
  const uint32_t*ed=g.read(bi);
  while(qid<reps.size()&&reps[qid]<int(b.vertex+b.count)){int u=reps[qid];assert(u>=int(b.vertex)&&mapping[u]==qid);r.clear();
   for(size_t j=g.offset[u]-b.arc;j<g.offset[u+1]-b.arc;j++){uint32_t e=ed[j];r.push_back((mapping[e>>4]<<4)|(e&15));}
   size_t count=r.size(),n=0;sort(r.begin(),r.end());for(size_t j=0;j<count;){size_t t=j+1;while(t<count&&(r[t]>>4)==(r[j]>>4))t++;r[n++]=r[t-1];j=t;}
   // Sample state rows also checked directly against the full physical-label generator.
   if(scancheck&&qid%scancheck==0){map<K,int>direct,actual;K key=physical_closure(k,g.states[u]);
    transitions(k,key,0,0,[&](K z,uint16_t en,uint16_t){K v=physical_closure(k,z);auto[it,ins]=direct.emplace(v,popcount(en));if(!ins)it->second=max(it->second,popcount(en));});
    for(size_t j=0;j<n;j++){uint32_t e=r[j];actual[physical_closure(k,g.states[reps[e>>4]])]=e&15;}assert(actual==direct);
   }
   w.add(qid,r,n);raw+=count;packed+=n;qid++;
  }
  if(bi%2000==0&&bi)cerr<<"projected "<<qid<<" classes, edges "<<packed<<" sec "<<elapsed()<<endl;
 }assert(qid==reps.size());w.finish(qid);cout<<"quotient "<<qid<<" distinct classes, "<<raw<<" representative edges, "<<packed<<" packed, zbytes "<<w.byte<<" sec "<<elapsed()<<endl;return 0;
}
int main(int argc,char**argv){if(argc!=6)return 2;int k=atoi(argv[1]);if(k<=10)return project<U64>(k,argv[2],argv[3],atoi(argv[4]),atoi(argv[5]));
 return project<U128>(k,argv[2],argv[3],atoi(argv[4]),atoi(argv[5]));}

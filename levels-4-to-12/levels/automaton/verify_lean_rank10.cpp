// Stream every legal projected physical action. The check mode needs just the
// two forbidden words and the 16-bit potential, plus the physical kernel source.
#define AHO_READER
#include "../c4upper/aho_mean.cpp"
#include <fstream>
#include <cstring>
#include <cstdlib>
struct Pair {uint64_t physical;uint8_t matcher;};
int main(int argc,char**argv){
 if(argc!=4&&argc!=7)return 2;string mode=argv[1];bool make=mode=="transfer";assert(make==(argc==7));Matcher matcher(argv[2]);int k=10;uint64_t first=0;for(int i=0;i<k;i++)first|=U64(1)<<T(i);
 // Include every genuine finite left boundary at the empty matcher. The order
 // of the sorted seed keys and the labeled-transition recursion is deterministic.
 vector<uint64_t> seed{0};for(int i=0;i<k;i++){unordered_map<U64,bool>seen;for(U64 old:seed)transitions(i,old,1,0,[&](U64 key,uint16_t,uint16_t){seen[key]=true;});seed.clear();for(auto[s,_]:seen)seed.push_back(s);}for(auto&s:seed)s|=first;seed.push_back(first);sort(seed.begin(),seed.end());seed.erase(unique(seed.begin(),seed.end()),seed.end());
 vector<uint16_t> H,fullH;unordered_map<uint64_t,int> base;unordered_map<uint64_t,int>extra;
 auto load=[](auto&v,const string&path){ifstream in(path,ios::binary);assert(in);in.seekg(0,ios::end);size_t size=in.tellg();in.seekg(0);assert(!(size%sizeof(v[0])));v.resize(size/sizeof(v[0]));in.read((char*)v.data(),size);assert(in);};
 if(make){vector<uint64_t>keys;load(keys,argv[4]);load(fullH,argv[5]);for(size_t i=0;i<keys.size();i++)if((keys[i]&first)==first)base[keys[i]]=i;vector<uint32_t>ex;load(ex,argv[6]);assert(ex.size()%2==0&&keys.size()+ex.size()/2==fullH.size());for(size_t i=0;i<ex.size();i+=2)extra[(uint64_t(ex[i+1])<<32)|ex[i]]=keys.size()+i/2;}
 else{assert(mode=="check");load(H,argv[3]);}
 unordered_map<uint64_t,uint32_t> id;id.reserve(680000);vector<Pair>states;
 auto intern=[&](U64 s,int h){assert(s< (1ULL<<55)&&h>=0&&h<256);uint64_t key=s|(uint64_t(h)<<55);auto[it,added]=id.emplace(key,states.size());if(added){states.push_back({s,uint8_t(h)});if(make){int bi=base.at(s),u=h?extra.at((uint64_t(h)<<32)|uint32_t(bi)):bi;H.push_back(fullH[u]);}else assert(it->second<H.size());}return it->second;};
 for(auto s:seed)intern(s,0);uint64_t checked=0;for(size_t u=0;u<states.size();u++){auto a=states[u];transitions(k,a.physical,0,0,[&](U64 z,uint16_t ends,uint16_t starts){int q=matcher.step(a.matcher,(uint32_t(ends)<<16)|starts);if(q<0)return;assert((z&first)==first);int v=intern(z,q),reward=popcount(ends);assert(int(H[u])>=int(H[v])+97*reward-307);checked++;});}
 assert(states.size()==H.size());if(make){ofstream o(argv[3],ios::binary);o.write((char*)H.data(),H.size()*2);assert(o);}
 cout<<"finite projected seeds "<<seed.size()<<", product states "<<states.size()<<", labeled allowed arcs "<<checked<<", potential range "<<*min_element(H.begin(),H.end())<<".."<<*max_element(H.begin(),H.end())<<", all 307/97 inequalities checked"<<endl;
}

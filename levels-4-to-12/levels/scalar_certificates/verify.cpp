// Standalone verification of integer cycle-mean bounds in the physical-label transfer.
#define main physical_build_main
#include "../c4upper/physical_compact.cpp"
#undef main
#include <unordered_set>
using std::string;
template<class K> struct Certificate {
 int rank,p,q;
 K first=0;
 vector<K> keys;
 unordered_map<K,uint32_t,Hash<K>> ids;
 vector<uint16_t> h;
 Certificate(int k,int numerator,int denominator):rank(k),p(numerator),q(denominator){
    for(int j=0;j<k;j++)first|=K(1)<<T(j);
 }
 uint32_t id(K key){
    auto [it,fresh]=ids.emplace(key,keys.size());if(fresh)keys.push_back(key);return it->second;
 }
 template<class X>vector<X> read(const string& f){
    ifstream in(f,ios::binary|ios::ate);assert(in);size_t n=in.tellg();assert(n%sizeof(X)==0);
    vector<X> a(n/sizeof(X));in.seekg(0);in.read((char*)a.data(),n);assert(in);return a;
 }
 void whole(string mode,const string&file,const string&ks,const string&vs){
    bool make=mode=="make",lift=mode=="lift";
    if(!make&&!lift)h=read<uint16_t>(file);
    unordered_map<K,uint16_t,Hash<K>> full;
    if(lift){
        auto full_keys=read<K>(ks),full_values=read<uint16_t>(vs);assert(full_keys.size()==full_values.size());
        for(size_t i=0;i<full_keys.size();i++)if((full_keys[i]&first)==first)full.emplace(full_keys[i],full_values[i]);
    }
    size_t edges=0;vector<uint32_t> ee;vector<size_t> off;id(first);
    for(size_t u=0;u<keys.size();u++){
        if(make)off.push_back(ee.size());
        if(lift)h.push_back(full.at(keys[u]));
        transitions(rank,keys[u],0,0,[&](K s,uint16_t en,uint16_t){
           assert((s&first)==first);auto v=id(s);++edges;int rew=popcount(en);
           if(make)ee.push_back((v<<4)|rew);
           else if(!lift){assert(u<h.size()&&v<h.size());assert(int(h[u])>=q*rew-p+int(h[v]));}
        });
    }
    if(make){
        off.push_back(ee.size());h.assign(keys.size(),0);unsigned passes=0,change;
        do{change=0;passes++;
           for(size_t u=keys.size();u-->0;){int v=h[u];for(size_t j=off[u];j<off[u+1];j++){
              auto e=ee[j];v=max(v,int(h[e>>4])+q*int(e&15)-p);}
              assert(v<65536);if(v>h[u]){h[u]=v;change++;}}
           assert(passes<3000);
        }while(change);
    }
    assert(h.size()==keys.size());
    if(lift||make){ofstream o(file,ios::binary);o.write((char*)h.data(),2*h.size());assert(o);}
    cout<<"rank "<<rank<<" "<<mode<<", "<<keys.size()<<" physical matrices, "<<edges<<" labeled actions, upper "<<p<<"/"<<q<<", H max "<<*max_element(h.begin(),h.end())<<endl;
 }
 void cycle(const string&f){
    ifstream in(f);assert(in);vector<pair<int,int>> actions;int en,st;while(in>>en>>st)actions.emplace_back(en,st);
    long sum=0;for(auto a:actions)sum+=popcount(unsigned(a.first));assert(sum*q==(long)p*actions.size());
    unordered_set<K,Hash<K>>seen;K v=0;int laps=0;
    while(seen.insert(v).second){
      laps++;assert(laps<10000);
      for(auto [wantend,wantstart]:actions){unsigned matches=0;K next=0;
        transitions(rank,v,0,0,[&](K s,uint16_t e,uint16_t a){if(e==wantend&&a==wantstart){next=s;matches++;}});
        assert(matches==1);v=next;}
    }
    cout<<"rank "<<rank<<" physical replay found a repeat after "<<laps<<" laps; "<<sum<<" exchanges per "<<actions.size()<<" labels"<<endl;
 }
};
template<class K>int run(int argc,char**argv){
 Certificate<K> c(atoi(argv[2]),atoi(argv[3]),atoi(argv[4]));string mode=argv[1];if(mode=="cycle")c.cycle(argv[5]);
 else{assert(mode=="check"||mode=="make"||mode=="lift");c.whole(mode,argv[5],argc>6?argv[6]:"",argc>7?argv[7]:"");}return 0;
}
int main(int argc,char**argv){if(argc!=6&&argc!=8)return 2;if(atoi(argv[2])<=10)return run<U64>(argc,argv);return run<U128>(argc,argv);}

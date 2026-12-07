// Finite left-to-right optimum for the physical-label exchange graph.
// Build its edge/state files with stretchability/physical_transfer.cpp first.
// Finite values are checked as entire integer layers, and path extraction
// verifies every physical exchange by lifting it to an ordinary reduced word.
#define main physical_builder_main
#include "../stretchability/physical_transfer.cpp"
#undef main
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <omp.h>
using namespace std;
using Score=int16_t;
constexpr Score no_score=-30000;
struct Previous {int score=no_score;U prev=0;uint16_t ends=0,starts=0;};
using Layer=unordered_map<U,Previous>;
struct Mask {uint16_t ends=0,starts=0;};
struct Prefix {
    vector<Layer> history;
    Prefix(int n,int k,int length){
        history.resize(length+1);history[0][0]={0,0,0,0};
        for(int i=0;i<length;i++){
            int m=based_size(n,k,i);auto &next=history[i+1];
            for(auto&[s,node]:history[i]){
                Builder b(m,s,i<k,i>=n-k);
                for(auto e:b.out){
                    int v=node.score+e.score;auto &q=next[e.state];
                    if(v>q.score)q={v,s,e.ends,e.starts};
                }
            }
        }
    }
    vector<Mask> trace(U last) const{
        vector<Mask> seq(history.size()-1);
        for(size_t i=seq.size();i>0;i--){
            const auto&r=history[i].at(last);seq[i-1]={r.ends,r.starts};last=r.prev;
        }
        assert(last==0);return seq;
    }
};
struct Terminal{
    vector<unordered_map<U,Previous>> memo;
    explicit Terminal(int k):memo(k+1){}
    int get(int m,U s){
        if(!m)return 0;
        auto& mp=memo[m];if(auto it=mp.find(s);it!=mp.end())return it->second.score;
        Previous best;Builder row(m,s,0,1);
        for(auto e:row.out){
            int remain=get(m-1,e.state);if(remain<0)continue;int v=e.score+remain;
            if(v>best.score)best={v,e.state,e.ends,e.starts};
        }
        mp[s]=best;return best.score;
    }
    void trace(int m,U s,vector<Mask>&out){
        for(;m>0;m--){auto z=memo[m].at(s);assert(z.score>=0);out.push_back({z.ends,z.starts});s=z.prev;}
    }
};
struct ArcRecord {int a,b;};
vector<pair<int,int>> word(const vector<Mask>&seq,int k){
    vector<ArcRecord> rec;
    for(int t=0;t<int(seq.size());t++){
        auto [ends,starts]=seq[t];
        vector<ArcRecord> next;
        int j=0,gap=0;
        for(;;gap++){
            int first=j;while(j<int(rec.size())&&rec[j].b>=0){next.push_back(rec[j]);j++;}
            if(starts>>gap&1){assert(first==j);next.push_back({t,-1});}
            if(j==int(rec.size()))break;
            auto edge=rec[j++];if(ends>>gap&1)edge.b=t;next.push_back(edge);
        }rec.swap(next);
    }
    vector<pair<int,int>> operations;vector<int> p(seq.size());iota(p.begin(),p.end(),0);
    auto exchange=[&](int i){assert(p[i]<p[i+1]);swap(p[i],p[i+1]);operations.emplace_back(0,i+1);};
    for(auto[a,b]:rec){
        assert(a>=0&&b>a);int i=find(p.begin(),p.end(),a)-p.begin(),j=find(p.begin(),p.end(),b)-p.begin();
        assert(i<k&&k<=j&&j<int(p.size()));
        for(int h=i;h<k-1;h++)exchange(h);for(int h=j-1;h>=k;h--)exchange(h);exchange(k-1);
    }
    return operations;
}
struct Raw {uint32_t src,dst;uint16_t end,start;};
struct Fixed {
    int k,S;vector<U> states;unordered_map<U,int> index;
    vector<uint32_t> edge,offset;
    Fixed(int rank,const string&file):k(rank){
        size_t len=filesystem::file_size(file+".states");assert(len%sizeof(U)==0);S=len/sizeof(U);
        states.resize(S);ifstream fs(file+".states",ios::binary);fs.read((char*)states.data(),len);assert(fs);
        index.reserve(S*2);for(int u=0;u<S;u++)index[states[u]]=u;
        offset.resize(S+1);size_t nedges=filesystem::file_size(file)/sizeof(Raw);edge.reserve(nedges);
        ifstream f(file,ios::binary);Raw a;bool ready=bool(f.read((char*)&a,sizeof(a)));vector<uint32_t> row;
        for(int u=0;u<S;u++){
            row.clear();offset[u]=edge.size();
            while(ready&&a.src==uint32_t(u)){
                assert(a.dst<uint32_t(S));row.push_back(a.dst*16+popcount(a.end));ready=bool(f.read((char*)&a,sizeof(a)));
            }
            sort(row.begin(),row.end());
            for(size_t j=0;j<row.size();j++)if(j+1==row.size()||row[j]/16!=row[j+1]/16)edge.push_back(row[j]);
        }assert(!ready);offset[S]=edge.size();cerr<<S<<" states, "<<nedges<<" source edges, "<<edge.size()<<" distinct weighted edges\n";
    }
    void update(const vector<Score>&p,vector<Score>&v)const{
        #pragma omp parallel for schedule(static)
        for(int u=0;u<S;u++){
            int best=no_score;for(uint32_t j=offset[u];j<offset[u+1];j++){
                auto e=edge[j];int base=p[e/16];if(base>=0)best=max(best,base+int(e&15));
            }v[u]=best;
        }
    }
};
#ifndef PHYSICAL_FINITE_LIBRARY
int main(int argc,char**argv){
    if(argc<6)return 2;
    int k=atoi(argv[1]),limit=atoi(argv[2]),pathmax=atoi(argv[3]);auto file=string(argv[4]),outname=string(argv[5]);
    omp_set_num_threads(argc>6?atoi(argv[6]):1);
    int ct=0;for(int j=0;j<13;j++)for(int i=0;i<=j;i++)tri[i][j]=ct++;
    assert((k+1)*(k+2)/2<=64);Fixed g(k,file);Prefix pref(2*k,k,k);Terminal term(k);
    vector<Score>prev(g.S),cur(g.S);for(int i=0;i<g.S;i++)prev[i]=term.get(k,g.states[i]);
    cerr<<"right boundary complete\n";
    vector<pair<int,int>> begin;for(auto&[s,val]:pref.history.back())begin.emplace_back(g.index.at(s),val.score);
    vector<int>opt,where;vector<vector<int8_t>> snapshot;unordered_map<uint64_t,int> seen;
    int start=-1,period=0,gain=0;
    for(int L=0;L<=limit;L++){
        int best=no_score,src=-1;
        for(auto[u,v]:begin)if(prev[u]>=0&&v+prev[u]>best)best=v+prev[u],src=u;
        assert(src>=0);opt.push_back(best);where.push_back(src);
        cout<<2*k+L<<" "<<best<<endl;
        vector<int8_t> snap(g.S);uint64_t h=14695981039346656037ULL;
        for(int i=0;i<g.S;i++){
            int d=prev[i]>=0?prev[i]-best:-128;assert(d>=-128&&d<=127);
            snap[i]=d;h^=uint8_t(d);h*=1099511628211ULL;
        }
        auto[it,newhash]=seen.emplace(h,L);
        if(!newhash&&snap==snapshot[it->second]){
            start=it->second;period=L-start;gain=best-opt[start];
            cout<<"exact-full-vector-shift "<<2*k+start<<" "<<2*k+L<<" "<<gain<<endl;break;
        }
        snapshot.emplace_back(move(snap));g.update(prev,cur);prev.swap(cur);
    }
    assert(start>=0);
    auto rep=[&](int l){return l<start?l:start+(l-start)%period;};
    auto value=[&](int u,int l){
        int m=rep(l),d=snapshot[m][u];if(d==-128)return int(no_score);
        return d+opt[m]+((l-m)/period)*gain;
    };
    int firstpath=argc>7?atoi(argv[7]):k;
    ofstream out(outname);out<<"{";
    for(int n=firstpath;n<=pathmax;n++){
        vector<Mask> sequence;int score;
        if(n<2*k){
            Prefix small(n,k,n);auto &last=small.history.back();
            auto it=max_element(last.begin(),last.end(),[](auto&a,auto&b){return a.second.score<b.second.score;});
            score=it->second.score;sequence=small.trace(it->first);
        }else{
            int l=n-2*k,r=rep(l),u=where[r];score=opt[r]+(l-r)/period*gain;
            sequence=pref.trace(g.states[u]);
            for(;l>0;l--){
                Builder row(k,g.states[u],0,0);bool found=false;
                for(auto e:row.out){int v=g.index.at(e.state);
                    if(value(u,l)==int(e.score)+value(v,l-1)){
                        sequence.push_back({e.ends,e.starts});u=v;found=true;break;
                    }
                }assert(found);
            }term.trace(k,g.states[u],sequence);
        }
        assert(int(sequence.size())==n);
        auto op=word(sequence,k);
        assert(count_if(op.begin(),op.end(),[&](auto a){return a.second==k;})==score);
        out<<(n>firstpath?",":"")<<"\""<<n<<"\":[";
        for(size_t j=0;j<op.size();j++)out<<(j?",":"")<<"[0,"<<op[j].second<<"]";
        out<<"]";
    }out<<"}\n";
}

#endif

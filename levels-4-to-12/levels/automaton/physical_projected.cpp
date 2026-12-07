// Finite boundary solver on compact CSR weights with a reflected right cap.
#define CAP_CHECK_LIBRARY
#include "physical_cap_check.cpp"
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
#include <zstd.h>

struct Mapped {
    int k,S;vector<U> state;vector<uint32_t> of;unordered_map<U,uint32_t> id;
    const uint32_t* arc=nullptr;size_t length=0;
    Mapped(int k_,const string&p):k(k_){
        auto read=[&](const string&suffix,auto&dest){
            auto z=filesystem::file_size(p+suffix);dest.resize(z/sizeof(dest[0]));ifstream f(p+suffix,ios::binary);
            f.read((char*)dest.data(),z);assert(f);
        };
        read(".states",state);S=state.size();read(".offsets",of);assert(of.size()==size_t(S+1));
        length=filesystem::file_size(p+".edges");assert(length/4==of.back());
        int fd=open((p+".edges").c_str(),O_RDONLY);assert(fd>=0);
        arc=(const uint32_t*)mmap(nullptr,length,PROT_READ,MAP_SHARED,fd,0);assert(arc!=MAP_FAILED);close(fd);
        id.reserve(S*1.05);for(int j=0;j<S;j++)id[state[j]]=j;
    }
    ~Mapped(){munmap((void*)arc,length);}
    void step(const vector<Score>&prev,vector<Score>&next)const{
        #pragma omp parallel for schedule(static)
        for(int u=0;u<S;u++){
            int best=no_score;
            for(uint32_t i=of[u];i<of[u+1];i++){uint32_t v=arc[i];best=max(best,prev[v>>4]+int(v&15));}
            next[u]=best;
        }
    }
};
struct Disjoint {
    vector<Cap> c;
    using Bits=array<uint64_t,64>;
    vector<Bits> permitted;
    Disjoint(vector<Cap>&& input):c(move(input)){
        permitted.resize((c.size()+63)/64);
        for(size_t i=0;i<c.size();i++)for(int bit=0;bit<64;bit++)
            if(!(c[i].mask>>bit&1))permitted[i/64][bit]|=U(1)<<(i%64);
    }
    const Cap&operator()(U m)const{
        if(!m)return c[0];
        for(size_t b=0;b<permitted.size();b++){
            uint64_t left=~U(0);
            for(uint64_t v=m;v&&left;v&=v-1)left&=permitted[b][countr_zero(v)];
            if(left)return c[b*64+countr_zero(left)];
        }assert(false);return c[0];
    }
};
struct Compressed {
    size_t width;vector<vector<char>> rows;
    explicit Compressed(size_t w):width(w){}
    void add(const vector<int8_t>&x){
        vector<char> tmp(ZSTD_compressBound(width));
        auto n=ZSTD_compress(tmp.data(),tmp.size(),x.data(),width,1);assert(!ZSTD_isError(n));tmp.resize(n);tmp.shrink_to_fit();rows.push_back(move(tmp));
    }
    void load(int i,vector<int8_t>&buf){
        buf.resize(width);auto &r=rows[i];size_t n=ZSTD_decompress(buf.data(),width,r.data(),r.size());assert(n==width);
    }
};
vector<ArcRecord> records(const vector<Mask>&seq){
    vector<ArcRecord> rec;
    for(int t=0;t<int(seq.size());t++){
        auto [ends,starts]=seq[t];vector<ArcRecord> next;int j=0;
        for(int gap=0;;gap++){
            int first=j;while(j<int(rec.size())&&rec[j].b>=0)next.push_back(rec[j++]);
            if(starts>>gap&1){assert(first==j);next.push_back({t,-1});}
            if(j==int(rec.size()))break;
            auto e=rec[j++];if(ends>>gap&1)e.b=t;next.push_back(e);
        }rec.swap(next);
    }return rec;
}
vector<ArcRecord> mergecaps(const vector<Mask>&left,const vector<Mask>&right,int n,int k){
    auto l=records(left),reverse=records(right);vector<ArcRecord> r;
    for(auto it=reverse.rbegin();it!=reverse.rend();it++)
        r.push_back({it->b<0?-1:n-1-it->b,n-1-it->a});
    vector<ArcRecord> both;size_t i=0,j=0;
    for(int b=0;b<=k;b++){
        size_t oldi=i,oldj=j;while(i<l.size()&&l[i].b>=0)both.push_back(l[i++]);
        while(j<r.size()&&r[j].a>=0)both.push_back(r[j++]);
        assert(i==oldi||j==oldj);
        if(b!=k){assert(i<l.size()&&j<r.size());both.push_back({l[i++].a,r[j++].b});}
    }
    assert(i==l.size()&&j==r.size());return both;
}
void write_geometry(ostream&out,const vector<ArcRecord>&events,int n,int k){
    vector<int> p(n);iota(p.begin(),p.end(),0);size_t ix=0;
    for(auto[a,b]:events){
        auto ia=find(p.begin(),p.end(),a)-p.begin(),ib=find(p.begin(),p.end(),b)-p.begin();
        assert(ia<k&&ib>=k&&ib<n&&a<b);
        vector<int> below;
        for(int i=0;i<k;i++)if(p[i]!=a)below.push_back(p[i]);
        sort(below.begin(),below.end());out<<(ix++?",":"")<<"["<<a<<","<<b<<",[";
        for(size_t i=0;i<below.size();i++)out<<(i?",":"")<<below[i];out<<"]]";
        auto swapup=[&](int i){assert(p[i]<p[i+1]);swap(p[i],p[i+1]);};
        for(int i=ia;i<k-1;i++)swapup(i);for(int i=ib-1;i>=k;i--)swapup(i);swapup(k-1);
    }
}
struct Job {int n,u,score;vector<Mask> left;};
#ifndef PHYSICAL_PROJECTED_LIBRARY
int main(int argc,char**argv){
    if(argc<7)return 2;int k=atoi(argv[1]),limit=atoi(argv[2]),low=atoi(argv[3]),high=atoi(argv[4]);
    omp_set_num_threads(argc>7?atoi(argv[7]):2);
    int ct=0;for(int j=0;j<k;j++)for(int i=0;i<=j;i++)tri[i][j]=ct++;
    assert(ct<64);for(int i=0;i<=k;i++)tri[i][k]=63;
    Mapped g(k,argv[5]);cerr<<"states "<<g.S<<" compact arcs "<<g.of.back()<<endl;
    Prefix pref(2*k,k,k);Disjoint choose(caps(pref,k));vector<Score> v(g.S),w(g.S);
    #pragma omp parallel for schedule(static)
    for(int u=0;u<g.S;u++)v[u]=k+choose(g.state[u]).score;
    cerr<<"reflected cap evaluated"<<endl;
    vector<pair<uint32_t,int>> left;for(auto&[s,a]:pref.history.back())left.emplace_back(g.id.at(s),a.score);
    Compressed archive(g.S);vector<int> opt,where;
    unordered_map<uint64_t,int> seen;int start=-1,period=0,gain=0;vector<int8_t> buf(g.S),other;
    for(int l=0;l<=limit;l++){
        int best=no_score;uint32_t src=0;
        for(auto [u,s]:left)if(v[u]+s>best)best=v[u]+s,src=u;
        opt.push_back(best);where.push_back(src);cout<<2*k+l<<" "<<best<<endl;
        uint64_t hash=14695981039346656037ULL;for(int i=0;i<g.S;i++){
            int a=v[i]-best;assert(a>=-127&&a<=127);buf[i]=a;hash^=uint8_t(a);hash*=1099511628211ULL;
        }
        auto[it,ins]=seen.emplace(hash,l);
        if(!ins){
            archive.load(it->second,other);
            if(other==buf){start=it->second;period=l-start;gain=best-opt[start];cout<<"exact-full-vector-shift "<<2*k+start<<" "<<2*k+l<<" "<<gain<<endl;break;}
        }
        archive.add(buf);g.step(v,w);v.swap(w);
    }
    if(start<0)return 1;auto rep=[&](int l){return l<start?l:start+(l-start)%period;};
    vector<Job> jobs;
    for(int n=max(2*k,low);n<=high;n++){
        int l=n-2*k,r=rep(l),u=where[r];jobs.push_back({n,u,opt[r]+gain*((l-r)/period),pref.trace(g.state[u])});
    }
    for(int l=high-2*k;l>0;l--){
        int a=rep(l),b=rep(l-1);archive.load(a,buf);archive.load(b,other);
        int offa=opt[a]+gain*((l-a)/period),offb=opt[b]+gain*((l-1-b)/period);
        for(auto&job:jobs)if(job.n-2*k>=l){
            int u=job.u;Builder row(k,g.state[u],0,0);bool ok=false;
            for(auto e:row.out){int z=g.id.at(e.state);
                if(buf[u]+offa==e.score+other[z]+offb){job.left.push_back({e.ends,e.starts});job.u=z;ok=true;break;}
            }assert(ok);
        }
    }
    ofstream out(argv[6]);out<<"{";bool first=true;
    for(int n=low;n<min(2*k,high+1);n++){
        Prefix small(n,k,n);auto &last=small.history.back();auto winner=max_element(last.begin(),last.end(),[](auto&a,auto&b){return a.second.score<b.second.score;});
        auto es=records(small.trace(winner->first));assert(int(es.size())==winner->second.score);
        out<<(first?"":",")<<"\""<<n<<"\":[";first=false;write_geometry(out,es,n,k);out<<"]";
    }
    for(auto&job:jobs){
        auto cap=choose(g.state[job.u]);auto es=mergecaps(job.left,pref.trace(cap.initial),job.n,k);
        assert(int(es.size())==job.score);
        out<<(first?"":",")<<"\""<<job.n<<"\":[";first=false;write_geometry(out,es,job.n,k);out<<"]";
    }out<<"}\n";
}

#endif

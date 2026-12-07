// Independent meet-in-the-middle right cap audit vs direct sequential closure.
#define PHYSICAL_FINITE_LIBRARY
#include "physical_finite.cpp"
U reversed_mask(int k,U value){
    U ans=0;
    for(int i=1;i<k;i++)for(int j=i;j<k;j++)
        if(value>>tri[k-j][k-i]&1)ans|=U(1)<<tri[i][j];
    return ans;
}
struct Cap {int score;U mask,initial;};
vector<Cap> caps(const Prefix&p,int k){
    unordered_map<U,Cap> unique;
    for(auto&[s,q]:p.history.back()){
        U nr=reversed_mask(k,s);
        auto [it,ok]=unique.emplace(nr,Cap{q.score,nr,s});
        if(!ok&&q.score>it->second.score)it->second={q.score,nr,s};
    }
    vector<Cap> cs,kept;for(auto&[s,c]:unique)cs.push_back(c);
    sort(cs.begin(),cs.end(),[](auto&a,auto&b){
        if(a.score!=b.score)return a.score>b.score;
        if(popcount(a.mask)!=popcount(b.mask))return popcount(a.mask)<popcount(b.mask);
        return a.mask<b.mask;
    });
    for(auto c:cs){bool ok=true;for(auto q:kept)if((q.mask&~c.mask)==0){ok=false;break;}if(ok)kept.push_back(c);}
    cerr<<"prefix histories: "<<p.history.back().size()<<" distinct internal masks: "<<cs.size()<<" undominated: "<<kept.size()<<endl;
    return kept;
}
 #ifndef CAP_CHECK_LIBRARY
int main(int argc,char**argv){
    int k=atoi(argv[1]);int at=0;for(int j=0;j<13;j++)for(int i=0;i<=j;i++)tri[i][j]=at++;
    assert(k<=10);Prefix p(2*k,k,k);auto c=caps(p,k);
    if(argc<3)return 0;
    string file=argv[2];ifstream f(file,ios::binary);assert(f);
    Terminal direct(k);size_t count=0;U state;
    while(f.read((char*)&state,sizeof(state))){
        int a=no_score;for(auto q:c)if(!(q.mask&state)){a=k+q.score;break;}
        assert(a>=0);int b=direct.get(k,state);
        if(a!=b){cout<<"mismatch "<<state<<" "<<a<<" "<<b<<endl;return 1;}count++;
    }
    cout<<"all "<<count<<" suffix values agree"<<endl;
}

#endif

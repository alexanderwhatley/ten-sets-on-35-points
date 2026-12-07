// The high-density subproblem. The permanently occupied first row leaves fewer live bits.
#define PHYSICAL_BLOCK_READER
#include "../c4upper/physical_blocks.cpp"

template<class K>int core_graph(int k,const string&prefix,int block,size_t estimate,bool compress){
    auto started=chrono::steady_clock::now();
    K required=0;for(int j=0;j<k;j++)required|=K(1)<<T(j);
    Intern<K> ids(estimate);ids.id(required);
    Writer *writer=compress?new Writer(prefix,block):nullptr;
    size_t actions=0,packed=0,relaxed=0;
    vector<uint32_t> row;
    for(uint32_t i=0;i<ids.keys.size();i++){
        row.clear();transitions(k,ids.keys[i],0,0,[&](K z,uint16_t ends,uint16_t){
            if((z&required)!=required)relaxed++;
            row.push_back((ids.id(z|required)<<4)|popcount(ends));});
        actions+=row.size();sort(row.begin(),row.end());size_t put=0;
        for(size_t d=0;d<row.size();){
            size_t q=d+1;while(q<row.size() && (row[d]>>4)==(row[q]>>4))q++;
            row[put++]=row[q-1];d=q;
        }
        packed+=put;if(writer)writer->add(i,row,put);
        if(i&&i%200000==0)cerr<<"visited "<<i<<" discovered "<<ids.keys.size()<<" actions "<<actions<<" packed "<<packed
           <<" relaxations "<<relaxed<<" seconds "<<chrono::duration<double>(chrono::steady_clock::now()-started).count()<<"\n";
    }
    if(writer){writer->finish(ids.keys.size());delete writer;
        auto fs=fopen((prefix+".states").c_str(),"wb");assert(fs);
        assert(fwrite(ids.keys.data(),sizeof(K),ids.keys.size(),fs)==ids.keys.size());fclose(fs);}
    cout<<"core rank "<<k<<" states "<<ids.keys.size()<<" actions "<<actions<<" packed "<<packed<<" relaxed "<<relaxed<<"\n";
    return 0;
}
#ifndef CORE_GRAPH_LIBRARY
int main(int argc,char**argv){
    if(argc<5)return 2;int k=atoi(argv[1]);size_t estimate=strtoull(argv[3],nullptr,10);
    bool save=atoi(argv[4]);if(k<=10)return core_graph<U64>(k,argv[2],2048,estimate,save);
    return core_graph<U128>(k,argv[2],2048,estimate,save);
}

#endif

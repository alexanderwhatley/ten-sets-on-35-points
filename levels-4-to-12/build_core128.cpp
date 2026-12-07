// Both layers of the packed finite-boundary driver read 128-bit graph keys.
#define CORE_GRAPH_LIBRARY
#include "levels/dominance/core_graph.cpp"
int main(int argc,char** argv) {
    if (argc!=3) return 2;
    int k=std::stoi(argv[1]);
    if (k!=10 && k!=11) return 2;
    size_t capacity=(k==10)?750000:5000000;
    return core_graph<U128>(k,argv[2],2048,capacity,true);
}

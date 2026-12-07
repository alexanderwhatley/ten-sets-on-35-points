// Standalone rank-twelve potential and zero-cost component check. A bounded
// cache changes the speed of classification, never the class assigned.
#define PHYSICAL_BLOCK_READER
#include "levels/c4upper/physical_blocks.cpp"
#include <set>
#include <tuple>

constexpr int rank_twelve = 12;
constexpr uint32_t class_count = 9679697;
using Action = std::tuple<uint32_t,uint32_t,uint16_t,uint16_t>;

static U128 closure(U128 key) {
    unsigned column[rank_twelve]{};
    U128 result=0;
    for (int j=1;j<rank_twelve;++j) {
        unsigned mask=unsigned(key>>T(j)) & ((1u<<(j+1))-2);
        for (int h=j;h>=1;--h) {
            if (mask & (1u<<h)) mask |= column[h] | column[h-1];
        }
        column[j]=mask;
        result |= U128(mask)<<T(j);
    }
    return result;
}
struct Classifier {
    Intern<U128> states{class_count};
    struct CacheEntry { U128 key; uint32_t id; };
    std::vector<CacheEntry> cache;
    Classifier() : cache(1u<<20) { states.id(0); }
    uint32_t id(U128 key) {
        auto& entry=cache[Hash<U128>{}(key)&(cache.size()-1)];
        if (entry.key == key) return entry.id;
        auto index=states.id(closure(key));
        if (index>=class_count) throw std::runtime_error("unexpected class");
        entry={key,index};
        return index;
    }
};
struct TightGraph {
    std::vector<uint32_t> offset{0}, edges;
    std::vector<uint32_t> components() const {
        const uint32_t n=offset.size()-1;
        std::vector<uint32_t> rev_offset(n+1);
        for (auto v:edges) ++rev_offset[v+1];
        std::partial_sum(rev_offset.begin(),rev_offset.end(),rev_offset.begin());
        std::vector<uint32_t> next=rev_offset, reverse(edges.size());
        for (uint32_t u=0;u<n;++u)
            for (auto j=offset[u];j<offset[u+1];++j) reverse[next[edges[j]]++]=u;
        next=offset;
        std::vector<char> seen(n);
        std::vector<uint32_t> stack, order, component(n,UINT32_MAX);
        order.reserve(n);
        for (uint32_t start=0;start<n;++start) {
            if (seen[start]) continue;
            seen[start]=1;
            stack.push_back(start);
            while (!stack.empty()) {
                auto u=stack.back();
                if (next[u]==offset[u+1]) {
                    order.push_back(u);
                    stack.pop_back();
                    continue;
                }
                auto v=edges[next[u]++];
                if (!seen[v]) { seen[v]=1; stack.push_back(v); }
            }
        }
        for (auto it=order.rbegin();it!=order.rend();++it) {
            auto root=*it;
            if (component[root]!=UINT32_MAX) continue;
            component[root]=root;
            stack.push_back(root);
            while (!stack.empty()) {
                auto v=stack.back();stack.pop_back();
                for (auto j=rev_offset[v];j<rev_offset[v+1];++j) {
                    auto u=reverse[j];
                    if (component[u]==UINT32_MAX) { component[u]=root;stack.push_back(u); }
                }
            }
        }
        return component;
    }
};
int main(int argc,char** argv) {
    if (argc!=4) { std::cerr << "usage: check_rank12_global POTENTIAL CRITICAL0 CRITICAL1\n"; return 2; }
    std::ifstream in(argv[1],std::ios::binary|std::ios::ate);
    if (!in || in.tellg()!=std::streamoff(2*class_count)) return 1;
    in.seekg(0);
    std::vector<uint16_t> h(class_count);
    in.read(reinterpret_cast<char*>(h.data()),2*h.size());
    if (!in) return 1;
    Classifier classes;
    uint64_t weighted=0, labeled=0;
    TightGraph zero;
    std::vector<uint32_t> row, tight;
    for (uint32_t u=0;u<classes.states.keys.size();++u) {
        row.clear();tight.clear();
        transitions(rank_twelve,classes.states.keys[u],0,0,[&](U128 key,uint16_t e,uint16_t){
            auto v=classes.id(key);int reward=std::popcount(e);
            int cost=int(h[u])-int(h[v])+140-41*reward;
            if (cost<0) {
                std::cerr << "negative cost at " << u << " -> " << v << '\n';std::exit(1);
            }
            row.push_back(v);
            if (cost==0) tight.push_back(v);
        });
        labeled+=row.size();
        std::sort(row.begin(),row.end());
        weighted+=std::unique(row.begin(),row.end())-row.begin();
        std::sort(tight.begin(),tight.end());
        tight.erase(std::unique(tight.begin(),tight.end()),tight.end());
        zero.edges.insert(zero.edges.end(),tight.begin(),tight.end());
        if (zero.edges.size()>UINT32_MAX) return 1;
        zero.offset.push_back(zero.edges.size());
        if ((u+1)%1000000==0)
            std::cerr << "checked " << u+1 << " classes, discovered " << classes.states.keys.size() << '\n';
    }
    if (classes.states.keys.size()!=class_count || weighted!=1922222022) return 1;
    auto component=zero.components();
    std::set<Action> actual,expected;
    std::set<uint32_t> cycle_vertices,cycle_components;
    for (uint32_t u=0;u<class_count;++u) {
        bool cyclic=false;
        for (auto j=zero.offset[u];j<zero.offset[u+1];++j)
            if (component[u]==component[zero.edges[j]]) cyclic=true;
        if (!cyclic) continue;
        cycle_vertices.insert(u);cycle_components.insert(component[u]);
        transitions(rank_twelve,classes.states.keys[u],0,0,[&](U128 key,uint16_t e,uint16_t s){
            auto v=classes.id(key);
            if (component[u]==component[v] && int(h[u])-int(h[v])+140==41*std::popcount(e))
                actual.emplace(u,v,e,s);
        });
    }
    for (int arg=2;arg<=3;++arg) {
        std::ifstream file(argv[arg]);uint32_t u,v;uint16_t e,s;
        if (!file) return 1;
        while (file>>u>>v>>e>>s) expected.emplace(u,v,e,s);
    }
    if (actual!=expected || actual.size()!=106 || cycle_vertices.size()!=94 || cycle_components.size()!=2)
        return 1;
    std::cout << class_count << " classes, " << labeled << " labeled actions, " << weighted
              << " weighted inequalities. All " << actual.size() << " cyclic zero-cost actions match.\n";
}

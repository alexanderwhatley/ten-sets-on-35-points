// Exact all-size pseudoline upper calculation for levels 4--9.
#define main compact_graph_generator_main
#include "levels/c4upper/physical_compact.cpp"
#undef main
#include <deque>

// Direct full-matrix builder for overlapping and terminal boundaries. It keeps
// the last column, which may carry gains after a final site has entered.
namespace reference {
#define main reference_graph_generator_main
#include "levels/stretchability/physical_transfer.cpp"
#undef main
}

using Scores = std::unordered_map<U64,int,Hash<U64>>;
static U64 first_row(int m) {
    U64 row = 0;
    for (int j = 0; j < m; ++j) row |= U64(1) << T(j);
    return row;
}
static void improve(Scores& scores, U64 state, int value) {
    auto [it, inserted] = scores.emplace(state,value);
    if (!inserted && value > it->second) it->second = value;
}
static int small_size(int n, int k) {
    Scores layer{{0,0}};
    for (int j = 0; j < n; ++j) {
        Scores next;
        int m = std::min(j,k) - std::max(0,j-n+k);
        for (auto [state,score] : layer) {
            reference::Builder choices(m,state,j<k,j>=n-k);
            for (auto move : choices.out) improve(next,move.state,score+move.score);
        }
        layer.swap(next);
    }
    int best = 0;
    for (const auto& entry : layer) best = std::max(best,entry.second);
    return best;
}
struct Terminal {
    std::vector<Scores> memo;
    explicit Terminal(int k) : memo(k+1) {}
    int score(int m, U64 state) {
        if (m == 0) return 0;
        // Drop the first row, including its bit in the final column. Every
        // site remaining to be supplied starts inactive.
        state &= ~first_row(m+1);
        auto found = memo[m].find(state);
        if (found != memo[m].end()) return found->second;
        int best = -1;
        reference::Builder choices(m,state,0,1);
        for (auto move : choices.out) {
            best = std::max(best,int(move.score)+score(m-1,move.state));
        }
        if (best < 0) std::abort();
        memo[m].emplace(state,best);
        return best;
    }
};
static void verify_rank(int k, int period, int gain) {
    for (int n=k;n<2*k;++n) std::cout << k << ' ' << n << ' ' << small_size(n,k) << '\n';
    Scores prefix{{0,0}};
    for (int j=0;j<k;++j) {
        Scores next;
        for (auto [key,value] : prefix)
            transitions(j,key,1,0,[&](U64 dest,uint16_t ends,uint16_t) {
                improve(next,dest,value+std::popcount(ends));
            });
        prefix.swap(next);
    }
    U64 row = first_row(k);
    std::unordered_map<U64,uint32_t,Hash<U64>> ids;
    std::vector<U64> keys;
    auto index = [&](U64 value) {
        value |= row;
        auto [it,fresh] = ids.emplace(value,keys.size());
        if (fresh) keys.push_back(value);
        return it->second;
    };
    std::vector<std::pair<uint32_t,int>> sources;
    for (auto [value,score] : prefix) sources.emplace_back(index(value),score);
    std::vector<size_t> offsets;
    std::vector<uint32_t> edges, buffer;
    for (size_t u=0;u<keys.size();++u) {
        offsets.push_back(edges.size());
        buffer.clear();
        transitions(k,keys[u],0,0,[&](U64 dest,uint16_t ends,uint16_t) {
            buffer.push_back(16*index(dest)+std::popcount(ends));
        });
        std::sort(buffer.begin(),buffer.end());
        for (size_t i=0;i<buffer.size();++i)
            if (i+1==buffer.size() || (buffer[i]>>4)!=(buffer[i+1]>>4))
                edges.push_back(buffer[i]);
    }
    offsets.push_back(edges.size());
    Terminal terminal(k);
    std::vector<int> values(keys.size()),next(keys.size()),earlier;
    for (size_t u=0;u<keys.size();++u) values[u]=terminal.score(k,keys[u]);
    const int base=225;
    for (int n=2*k;n<=base+period;++n) {
        int best=0;
        for (auto [index,score] : sources) best=std::max(best,score+values[index]);
        std::cout << k << ' ' << n << ' ' << best << '\n';
        if (n==base) earlier=values;
        if (n==base+period) break;
        for (size_t u=0;u<keys.size();++u) {
            int high=-1;
            for (size_t j=offsets[u];j<offsets[u+1];++j) {
                uint32_t edge=edges[j];
                high=std::max(high,values[edge>>4]+int(edge&15));
            }
            next[u]=high;
        }
        values.swap(next);
    }
    for (size_t u=0;u<keys.size();++u)
        if (values[u]!=earlier[u]+gain) {
            std::cerr << "failed full-vector recurrence at level " << k << '\n';
            std::exit(1);
        }
    std::cerr << "k=" << k << " verified all " << keys.size() << " suffix coordinates, n="
              << base << " to " << base+period << ", increment " << gain << '\n';
}
int main() {
    int bit=0;
    for (int j=0;j<13;++j) for (int i=0;i<=j;++i) reference::tri[i][j]=bit++;
    const int periods[]={10,18,21,7,15,53}, gains[]={21,42,53,19,43,160};
    for (int k=4;k<=9;++k) verify_rank(k,periods[k-4],gains[k-4]);
}

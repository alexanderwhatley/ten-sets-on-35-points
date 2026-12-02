// Exhaustive verifier for the 35-site certificate. Enumerate every labeled arc
// in memory and retain only arcs attaining equality in the supplied potential.
#define main unused_graph_writer
#include "physical_compact.cpp"
#undef main
#include <stdexcept>

constexpr int Rank = 10;
constexpr uint32_t Anchor = 2866577;
constexpr uint32_t NumStates = 4204379;
struct Arc { uint32_t target; uint16_t ends, starts; };

void check(bool ok, const char* message) {
    if (!ok) throw runtime_error(message);
}

vector<uint16_t> load_potential(const char* filename) {
    ifstream file(filename, ios::binary);
    vector<uint16_t> potential;
    potential.reserve(NumStates);
    char pair[2];
    while (file.read(pair, 2)) {
        potential.push_back(uint8_t(pair[0]) | (unsigned(uint8_t(pair[1])) << 8));
    }
    check(file.eof() && file.gcount() == 0 && potential.size() == NumStates,
          "malformed potential");
    return potential;
}

int main(int argc, char** argv) {
    if (argc != 3) return 2;
    auto potential = load_potential(argv[1]);
    vector<U64> states{0};
    for (int m = 0; m < Rank; ++m) {
        unordered_map<U64, bool, Hash<U64>> seen;
        vector<U64> next;
        for (auto key : states) transitions(m, key, 1, 0,
            [&](U64 dst, uint16_t, uint16_t) {
                if (seen.emplace(dst, true).second) next.push_back(dst);
            });
        states.swap(next);
    }
    check(states.size() == 443535, "initial count mismatch");
    states.reserve(NumStates);
    unordered_map<U64, uint32_t, Hash<U64>> ids;
    ids.reserve(NumStates);
    for (uint32_t i = 0; i < states.size(); ++i) ids.emplace(states[i], i);
    vector<uint32_t> begin{0}, indegree(NumStates);
    begin.reserve(NumStates+1);
    vector<Arc> tight;
    tight.reserve(7000000);
    uint64_t all = 0;
    for (uint32_t u = 0; u < states.size(); ++u) {
        transitions(Rank, states[u], 0, 0, [&](U64 key, uint16_t ends, uint16_t starts) {
            auto [it, inserted] = ids.emplace(key, states.size());
            if (inserted) {
                check(states.size() < NumStates, "unexpected extra state");
                states.push_back(key);
            }
            uint32_t v = it->second;
            const int slack = int(potential[u]) - int(potential[v]) - 35*popcount(ends) + 111;
            check(slack >= 0, "potential fails on a labeled arc");
            ++all;
            if (slack == 0) {
                tight.push_back({v, ends, starts});
                if (u != Anchor && v != Anchor) ++indegree[v];
            }
        });
        check(tight.size() <= UINT32_MAX, "tight arc index overflow");
        begin.push_back(tight.size());
    }
    check(states.size() == NumStates && all == 549120915, "enumeration count mismatch");
    cout << states.size() << " states, " << all << " labeled transitions, " << tight.size()
         << " tight labeled transitions. All potential inequalities hold." << endl;
    vector<uint32_t> order;
    order.reserve(NumStates);
    for (uint32_t u = 0; u < NumStates; ++u) {
        if (u != Anchor && !indegree[u]) order.push_back(u);
    }
    for (size_t i = 0; i < order.size(); ++i) {
        auto u = order[i];
        for (auto j = begin[u]; j < begin[u+1]; ++j) {
            auto v = tight[j].target;
            if (v != Anchor && --indegree[v] == 0) order.push_back(v);
        }
    }
    check(order.size() == NumStates-1, "a tight cycle avoids the anchor");

    // The graph off Anchor is a DAG. A tight arc lies on a closed walk iff
    // its source is reachable from Anchor and its target can reach Anchor.
    vector<uint8_t> from(NumStates), to(NumStates);
    from[Anchor] = to[Anchor] = true;
    for (auto j = begin[Anchor]; j < begin[Anchor+1]; ++j) from[tight[j].target] = true;
    for (auto u : order) if (from[u]) {
        for (auto j = begin[u]; j < begin[u+1]; ++j) from[tight[j].target] = true;
    }
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        auto u = *it;
        for (auto j = begin[u]; j < begin[u+1]; ++j) to[u] |= to[tight[j].target];
    }
    ofstream out(argv[2]);
    uint32_t nodes = 0, edges = 0;
    for (uint32_t u = 0; u < NumStates; ++u) if (from[u] && to[u]) {
        ++nodes;
        for (auto j = begin[u]; j < begin[u+1]; ++j) {
            auto [v, ends, starts] = tight[j];
            if (to[v]) {
                out << u << " " << v << " " << ends << " " << starts << "\n";
                ++edges;
            }
        }
    }
    out.close();
    check(out.good() && nodes == 60 && edges == 70, "unexpected recurrent graph");
    cout << "Removing the anchor leaves " << order.size() << " topologically ordered states. "
         << nodes << " recurrent states, " << edges << " recurrent labeled arcs." << endl;
}

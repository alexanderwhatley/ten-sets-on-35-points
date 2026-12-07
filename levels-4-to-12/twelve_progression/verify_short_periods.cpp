// Exhaust fixed-length returns for the first intermediate density at rank twelve.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

struct Edge { int vertex, cost; };
using Graph = std::vector<std::vector<Edge>>;

void check(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

std::vector<char> return_roots(const Graph& out, const Graph& back, const std::vector<int>& phase,
                int length, int budget) {
    check(140*length%41 == budget && 2*budget < 41, "Invalid target");
    int n = out.size();
    std::array<std::vector<int>, 41> groups;
    for (int u = 0; u < n; ++u) groups[phase[u]].push_back(u);
    std::vector<char> found(n, false);
    std::vector<unsigned char> to_root(n, 127);
    std::vector<uint64_t> old(n), next(n);
    for (int h = 0; h < 41; ++h) {
        const auto& roots = groups[h];
        for (size_t first = 0; first < roots.size(); first += 64) {
            int count = std::min<size_t>(64, roots.size()-first);
            std::vector<std::vector<int>> buckets(budget+1);
            std::vector<int> changed, active, next_active;
            for (int j = 0; j < count; ++j) {
                int u = roots[first+j];
                to_root[u] = 0;
                buckets[0].push_back(u);
                changed.push_back(u);
                active.push_back(u);
                old[u] = uint64_t(1)<<j;
            }
            // Minimum return cost to any root in this batch, truncated at the budget.
            for (int cost = 0; cost <= budget; ++cost) {
                for (size_t i = 0; i < buckets[cost].size(); ++i) {
                    int v = buckets[cost][i];
                    if (to_root[v] != cost) continue;
                    for (auto e : back[v]) {
                        int alt = cost+e.cost;
                        if (alt > budget || alt >= to_root[e.vertex]) continue;
                        if (to_root[e.vertex] == 127) changed.push_back(e.vertex);
                        to_root[e.vertex] = alt;
                        buckets[alt].push_back(e.vertex);
                    }
                }
            }
            for (int t = 0; t < length && !active.empty(); ++t) {
                for (int u : active) {
                    int spent = (h + 140*t - phase[u]+41)%41;
                    check(spent <= budget, "Residue outside retained cost range");
                    for (auto e : out[u]) {
                        if (spent+e.cost+to_root[e.vertex] > budget) continue;
                        if (next[e.vertex] == 0) next_active.push_back(e.vertex);
                        next[e.vertex] |= old[u];
                    }
                    old[u] = 0;
                }
                active.swap(next_active);
                next_active.clear();
                old.swap(next);
            }
            for (int j = 0; j < count; ++j)
                if (old[roots[first+j]] & (uint64_t(1)<<j)) found[roots[first+j]] = true;
            for (int u : active) old[u] = 0;
            for (int u : changed) to_root[u] = 127;
        }
    }
    return found;
}

int main(int argc, char** argv) {
    check(argc == 2, "Supply the 109-step graph as argument");
    std::vector<int> raw;
    std::unordered_map<int,int> index;
    auto id = [&](int label) {
        auto [position, added] = index.emplace(label, index.size());
        if (added) raw.push_back(label);
        return position->second;
    };
    std::vector<std::array<int,5>> arcs;
    int a, b, ending, starting, cost;
    while (std::cin >> a >> b >> ending >> starting >> cost) {
        check(0 <= cost && cost <= 9, "Invalid arc cost");
        arcs.push_back({id(a), id(b), cost, ending, starting});
    }
    check(std::cin.eof() && index.size() == 568961 && arcs.size() == 1190246,
          "Invalid nine-unit graph");
    Graph out(index.size()), back(index.size());
    for (auto [u,v,c,en,st] : arcs) {
        out[u].push_back({v,c});
        back[v].push_back({u,c});
    }
    std::vector<int> phase(out.size(),-1), todo{0};
    phase[0] = 0;
    for (size_t i = 0; i < todo.size(); ++i) {
        int u = todo[i];
        for (auto e : out[u]) {
            int h = (phase[u]+140-e.cost)%41;
            if (phase[e.vertex] < 0) {
                phase[e.vertex] = h;
                todo.push_back(e.vertex);
            } else {
                check(phase[e.vertex] == h, "Inconsistent arc residues");
            }
        }
    }
    check(todo.size() == out.size(), "Incomplete graph reachability");
    for (const auto [n, reward] : {std::pair{80,273}, {97,331}, {109,372}}) {
        auto found = return_roots(out,back,phase,n,140*n-41*reward);
        int total = std::count(found.begin(), found.end(), true);
        check(total == (n==109 ? 333 : 0), "Unexpected number of fixed-length return roots");
        if (n == 109) {
            std::set<std::array<int,5>> actual, expected;
            for (auto [u,v,c,en,st] : arcs)
                if (c <= 8 && found[u] && found[v]) actual.insert({raw[u],raw[v],en,st,c});
            std::ifstream input(argv[1]);
            int u,v,e,s,d;
            while (input >> u >> v >> e >> s >> d) expected.insert({u,v,e,s,d});
            check(input.eof() && actual == expected && actual.size() == 413,
                  "Supplied 109-step graph does not equal the induced graph");
        }
        std::cout << n << " steps at reward " << reward << ": "
                  << (total ? "attained" : "excluded") << std::endl;
    }
}

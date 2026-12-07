// Rebuild the two-word product and test the supplied integer upper certificate.
#define AHO_CORE
#define AHO_READER
#include "levels/c4upper/aho_mean.cpp"

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "usage: check_rank11_upper GRAPH_PREFIX WORDS POTENTIAL\n";
        return 2;
    }
    Prod graph(11, argv[1], argv[2]);
    View<uint16_t> potential(argv[3]);
    if (potential.n != static_cast<size_t>(graph.n)) return 1;
    uint64_t inequalities = 0;
    for (int u = 0; u < graph.n; ++u) {
        auto [begin,end] = graph.row(u);
        for (auto it = begin; it != end; ++it) {
            const uint32_t edge = *it;
            const int v = edge >> 4;
            const int reward = edge & 15;
            if (int(potential[u]) - int(potential[v]) + 56 - 17*reward < 0) {
                std::cerr << "negative slack on " << u << " -> " << v << '\n';
                return 1;
            }
            ++inequalities;
        }
    }
    std::cout << graph.n << " product states, " << inequalities
              << " weighted inequalities verified at 56/17\n";
    return graph.n == 4213964 && inequalities == 463326747 ? 0 : 1;
}

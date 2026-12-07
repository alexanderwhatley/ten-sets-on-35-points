// Read the recurrent nine-unit quotient graph on standard input.
// Write the two small excursion graphs to the paths on the command line.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

using Neighbors = std::vector<std::vector<int>>;
struct Arc {int u,v,ending,starting,cost;};
struct Edge {int vertex,cost;};
using Graph = std::vector<std::vector<Edge>>;

void require(bool condition,const char* message){
    if(!condition)throw std::runtime_error(message);
}
std::vector<std::vector<int>> zero_components(const Neighbors& out, const Neighbors& in) {
    int n = out.size();
    std::vector<char> visited(n);
    std::vector<int> post;
    for (int root = 0; root < n; ++root) {
        if (visited[root]) continue;
        visited[root] = true;
        std::vector<std::pair<int, size_t>> stack{{root, 0}};
        while (!stack.empty()) {
            auto& [u, i] = stack.back();
            if (i == out[u].size()) {
                post.push_back(u);
                stack.pop_back();
            } else {
                int v = out[u][i++];
                if (!visited[v]) {
                    visited[v] = true;
                    stack.emplace_back(v, 0);
                }
            }
        }
    }
    std::fill(visited.begin(), visited.end(), false);
    std::vector<std::vector<int>> result;
    for (auto it = post.rbegin(); it != post.rend(); ++it) {
        if (visited[*it]) continue;
        std::vector<int> group{*it};
        visited[*it] = true;
        for (size_t i = 0; i < group.size(); ++i)
            for (int v : in[group[i]])
                if (!visited[v]) { visited[v] = true; group.push_back(v); }
        if (group.size() > 1 || std::find(out[*it].begin(), out[*it].end(), *it) != out[*it].end())
            result.push_back(std::move(group));
    }
    return result;
}


std::vector<int> distances(const Graph& graph, int source, int bound) {
    std::vector<int> result(graph.size(),bound+1);
    std::vector<std::vector<int>> buckets(bound+1);
    result[source]=0;
    buckets[0].push_back(source);
    for(int cost=0;cost<=bound;++cost){
        for(size_t i=0;i<buckets[cost].size();++i){
            int u=buckets[cost][i];
            if(result[u]!=cost)continue;
            for(auto edge:graph[u]){
                int next=cost+edge.cost;
                if(next<=bound && next<result[edge.vertex]){
                    result[edge.vertex]=next;
                    buckets[next].push_back(edge.vertex);
                }
            }
        }
    }
    return result;
}

int main(int argc, char **argv){
    require(argc==3,"Pass two output paths for the two excursion tables");
    std::vector<int> raw;
    std::unordered_map<int,int> indices;
    auto index=[&](int label){
        auto [it,added]=indices.emplace(label,indices.size());
        if(added)raw.push_back(label);
        return it->second;
    };
    int u,v,en,st,c;
    std::vector<Arc> arcs;
    while(std::cin>>u>>v>>en>>st>>c){
        require(0<=c&&c<=9,"Invalid arc cost for the nine-unit graph");
        arcs.push_back({index(u),index(v),en,st,c});
    }
    int n=indices.size();
    require(std::cin.eof()&&n==568961&&arcs.size()==1190246,"Bad nine-unit graph");
    Graph out(n),back(n);
    Neighbors zero(n),zero_back(n);
    for(auto a:arcs){
        out[a.u].push_back({a.v,a.cost});
        back[a.v].push_back({a.u,a.cost});
        if(a.cost==0){zero[a.u].push_back(a.v);zero_back[a.v].push_back(a.u);}
    }
    auto components=zero_components(zero,zero_back);
    require(components.size()==2,"Unexpected number of zero-cost recurrent components");
    auto first_raw=[&](const std::vector<int>& component){
        int value=raw[component.front()];
        for(int i:component)value=std::min(value,raw[i]);
        return value;
    };
    std::sort(components.begin(),components.end(),[&](auto& a,auto& b){
        return first_raw(a)>first_raw(b);
    });
    std::vector<bool> critical(n);
    for(int j=0;j<2;++j){
        auto& component=components[j];
        require(component.size()==47,"Unexpected critical component size");
        for(int i:component)critical[i]=true;
        int root=component.front();
        // Any excursion visiting this zero component can be extended back to
        // its representative along zero-cost arcs. Track all costs through nine.
        constexpr int max_cost = 9;
        std::vector<std::array<bool,max_cost+1>> seen(n);
        std::vector<std::pair<int,int>> queue{{root,0}};
        seen[root][0] = true;
        for (std::size_t i = 0; i < queue.size(); ++i) {
            auto [u, cost] = queue[i];
            for (auto edge : out[u]) {
                int next = cost + edge.cost;
                if (next <= max_cost && !seen[edge.vertex][next]) {
                    seen[edge.vertex][next] = true;
                    queue.emplace_back(edge.vertex, next);
                }
            }
        }
        for (int cost = 1; cost <= max_cost; ++cost)
            require(seen[root][cost] == (cost == 8), "Unexpected critical return cost through nine");
        std::cout << "Only zero and eight occur as critical return costs through nine.\n";
        const int budget=8;
        auto from=distances(out,root,budget),to=distances(back,root,budget);
        std::set<std::array<int,5>> restricted;
        for(auto a:arcs){
            if(from[a.u]+a.cost+to[a.v]<=budget){
                restricted.insert({raw[a.u],raw[a.v],a.ending,a.starting,a.cost});
            }
        }
        require(restricted.size()==(j==0?256:248),"Unexpected excursion graph");
        std::ofstream file(argv[j+1]);
        for(auto a:restricted)file<<a[0]<<" "<<a[1]<<" "<<a[2]<<" "<<a[3]<<" "<<a[4]<<"\n";
        require(file.good(),"Could not write excursion graph");
        std::cout<<"Component "<<j<<": "<<component.size()<<" states, "
                 <<restricted.size()<<" arcs on returns of cost at most eight.\n";
    }

    // Check H(u) >= 1 - 18c + H(v) for every relevant off-critical arc.
    // Summing this inequality proves length <= 18 times cost on any cycle.
    std::vector<Arc> remaining;
    for(auto a:arcs){
        if(!critical[a.u]&&!critical[a.v])remaining.push_back(a);
    }
    require(remaining.size()>=1127678,"Missing off-critical arcs");
    std::vector<int> H(n);
    int passes=0;
    for(;passes<=200;++passes){
        bool changed=false;
        for(auto a:remaining){
            int candidate=H[a.v]+1-18*a.cost;
            if(H[a.u]<candidate){H[a.u]=candidate;changed=true;}
        }
        if(!changed)break;
    }
    require(passes<=200,"No potential found for the off-critical length bound");
    for(auto a:remaining)require(H[a.u]>=1-18*a.cost+H[a.v],"Bad off-critical potential");
    std::cout<<"Checked "<<remaining.size()<<" off-critical arc inequalities. Every such closed walk has length at most 18 times its cost.\n";
}

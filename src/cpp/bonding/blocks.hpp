#pragma once
#include "reduce.hpp"
#include <algorithm>
#include <stdexcept>
namespace reduced {
// Iterative lowlinks; each bridge counts as a separate two-vertex block.
struct Decomposition {
    std::vector<V> blocks;
    int components = 0, max_edges = 0, nontrivial = 0;
    Decomposition(int n, const Edges &es) {
        std::vector<V> adj(n);
        for (int k = 0; k < int(es.size()); k++) {
            adj[es[k].i].push_back(k);
            adj[es[k].j].push_back(k);
        }
        V seen(n), low(n), index(n), parent(n, -1), open, stk;
        int step = 0;
        auto other = [&](int e, int i) { return es[e].i ^ es[e].j ^ i; };
        for (int root = 0; root < n; root++)
            if (!seen[root]) {
                ++components;
                stk.push_back(root);
                seen[root] = low[root] = ++step;
                while (!stk.empty()) {
                    int u = stk.back();
                    if (index[u] < int(adj[u].size())) {
                        int e = adj[u][index[u]++];
                        if (e == parent[u])
                            continue;
                        int v = other(e, u);
                        if (!seen[v]) {
                            parent[v] = e;
                            open.push_back(e);
                            seen[v] = low[v] = ++step;
                            stk.push_back(v);
                        } else if (seen[v] < seen[u]) {
                            open.push_back(e);
                            low[u] = std::min(low[u], seen[v]);
                        }
                        continue;
                    }
                    stk.pop_back();
                    if (u == root)
                        continue;
                    int p = other(parent[u], u);
                    low[p] = std::min(low[p], low[u]);
                    if (low[u] < seen[p])
                        continue;
                    blocks.emplace_back();
                    do {
                        int k = open.back();
                        open.pop_back();
                        blocks.back().push_back(k);
                    } while (blocks.back().back() != parent[u]);
                    int m = blocks.back().size();
                    nontrivial += m > 1;
                    max_edges = std::max(max_edges, m);
                }
            }
    }
};
} // namespace reduced

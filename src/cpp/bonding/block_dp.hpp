#pragma once
#include "blocks.hpp"
#include <bitset>
#include <utility>
namespace reduced {
// Small residual components only. A tie intersects the sets of forced
// edges. Independent subtrees have disjoint edges, so addition takes union.
constexpr int max_component = 128, max_block = 12;
struct Value {
    long long score = -1;
    std::bitset<max_component> forced;
    void offer(const Value &x) {
        if (score < x.score)
            *this = x;
        else if (score == x.score)
            forced &= x.forced;
    }
    Value plus(const Value &x) const {
        if (score < 0 || x.score < 0)
            return {};
        return {score + x.score, forced | x.forced};
    }
};
inline std::pair<long long, V> solveBlocks(const V &b, const Edges &es, const Decomposition &a) {
    // Bipartite incidence tree of vertices and blocks, rooted at atom 0.
    int n = b.size(), N = n + a.blocks.size();
    std::vector<V> adj(N);
    V last(n, -1);
    for (int u = n; u < N; u++)
        for (int k : a.blocks[u - n])
            for (int v : {es[k].i, es[k].j})
                if (last[v] != u) {
                    last[v] = u;
                    adj[v].push_back(u);
                    adj[u].push_back(v);
                }
    V order{0}, parent(N, -1);
    for (int i = 0; i < int(order.size()); i++) {
        int u = order[i];
        for (int v : adj[u])
            if (v != parent[u]) {
                parent[v] = u;
                order.push_back(v);
            }
    }
    if (int(order.size()) != N)
        throw std::logic_error("disconnected component");
    using Table = std::vector<Value>;
    std::vector<Table> msg(N);
    V used(n);
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        int u = *it, p = parent[u];
        auto &out = msg[u];
        if (u < n) {
            // out[k] reserves k incidences for the parent block.
            int cap = std::min(b[u], int(es.size()));
            out.resize(cap + 1);
            out[0].score = 0;
            for (int v : adj[u])
                if (v != p) {
                    Table next(cap + 1);
                    for (int i = 0; i <= cap; i++)
                        if (out[i].score >= 0)
                            for (int j = 0; i + j <= cap && j < int(msg[v].size()); j++)
                                next[i + j].offer(out[i].plus(msg[v][j]));
                    out.swap(next);
                }
            for (int i = 1; i <= cap; i++)
                out[i].offer(out[i - 1]);
            std::reverse(out.begin(), out.end());
        } else {
            // out[k] spends exactly k incidences at the parent atom.
            auto &edges = a.blocks[u - n];
            int m = edges.size();
            out.resize(1 + std::min(b[p], m));
            for (int mask = 0; mask < (1 << m); mask++) {
                for (int v : adj[u])
                    used[v] = 0;
                Value x{0, {}};
                for (int i = 0; i < m; i++)
                    if (mask & (1 << i)) {
                        int k = edges[i];
                        auto e = es[k];
                        if (++used[e.i] > b[e.i] || ++used[e.j] > b[e.j]) {
                            x.score = -1;
                            break;
                        }
                        x.score += e.w;
                        x.forced.set(k);
                    }
                if (x.score < 0)
                    continue;
                for (int v : adj[u])
                    if (v != p)
                        x = x.plus(msg[v][used[v]]);
                out[used[p]].offer(x);
            }
        }
    }
    V res(es.size());
    for (int k = 0; k < int(es.size()); k++)
        res[k] = msg[0][0].forced.test(k);
    return {msg[0][0].score, std::move(res)};
}
} // namespace reduced

#include "reduce.hpp"
#include "block_dp.hpp"
#include <algorithm>
#include <functional>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace reduced {
using I = long long;
constexpr I inf = I(1) << 50;
constexpr int chord_limit = 8;
using Adj = std::vector<V>;

// Upper bound on the cost to vacate one slot for a currently absent edge.
static I cost(const V &sorted, int b, int w) {
    if (!b)
        return inf;
    if (int(sorted.size()) <= b)
        return 0;
    return sorted[b - 1] <= w ? sorted[b] : sorted[b - 1];
}
static void peel(V &b, const Edges &e, V &state, V &active) {
    Adj weights(b.size());
    std::vector<std::vector<I>> values(b.size());
    std::vector<I> floor(b.size());
    while (!active.empty()) {
        for (auto &t : weights)
            t.clear();
        for (auto &t : values)
            t.clear();
        for (int k : active) {
            auto [i, j, w] = e[k];
            weights[i].push_back(w);
            weights[j].push_back(w);
        }
        for (auto &t : weights)
            std::sort(t.begin(), t.end(), std::greater<int>());
        for (int k : active) {
            auto [i, j, w] = e[k];
            I a = cost(weights[i], b[i], w), z = cost(weights[j], b[j], w);
            if (w > a + z)
                state[k] = 1;
            values[i].push_back(w - z);
            values[j].push_back(w - a);
        }
        for (int i = 0; i < int(b.size()); i++) {
            auto &t = values[i];
            if (!b[i])
                floor[i] = inf;
            else if (int(t.size()) < b[i])
                floor[i] = 0;
            else {
                auto p = t.begin() + b[i] - 1;
                std::nth_element(t.begin(), p, t.end(), std::greater<I>());
                floor[i] = *p;
            }
        }
        int pos = 0;
        for (int k : active) {
            auto [i, j, w] = e[k];
            // Strict tests based on the same frozen graph for this round.
            if (w < std::max(floor[i], floor[j])) {
                if (state[k] == 1)
                    throw std::logic_error("contradictory exchange bounds");
                state[k] = 0;
            }
            if (state[k] == 1) {
                --b[i];
                --b[j];
            }
            if (state[k] < 0)
                active[pos++] = k;
        }
        if (pos == int(active.size()))
            break;
        active.resize(pos);
    }
}

// A spanning tree plus r chords. Hold the r choices fixed and compute the
// optimum and its intersection by two passes of exact tree messages.
static V treeSolve(const V &cap, const Edges &e) {
    int n = cap.size(), m = e.size(), r = m - n + 1;
    if (r >= 3 && m <= max_component) {
        Decomposition a(n, e);
        if (a.components == 1 && a.nontrivial >= 2 && a.max_edges <= max_block) {
            auto result = solveBlocks(cap, e, a);
            return result.second;
        }
    }
    if (r > chord_limit) {
        bm::Stats st;
        return bm::solve(cap, e, st);
    }
    Adj adj(n);
    for (int k = 0; k < m; k++) {
        adj[e[k].i].push_back(k);
        adj[e[k].j].push_back(k);
    }
    V order{0}, parent(n, -1), isTree(m), extra;
    parent[0] = -2;
    auto other = [&](int k, int i) { return e[k].i ^ e[k].j ^ i; };
    for (int t = 0; t < int(order.size()); t++) {
        int i = order[t];
        for (int k : adj[i]) {
            int j = other(k, i);
            if (parent[j] == -1) {
                parent[j] = k;
                order.push_back(j);
                isTree[k] = 1;
            }
        }
    }
    for (int k = 0; k < m; k++)
        if (!isTree[k])
            extra.push_back(k);
    if (int(extra.size()) != r)
        throw std::logic_error("disconnected graph");
    V common(m), take(m);
    I best = -1;
    std::vector<I> down(n), up(n), gain;
    for (int mask = 0; mask < (1 << r); mask++) {
        V b = cap;
        I score = 0;
        bool ok = true;
        for (int j = 0; j < r; j++) {
            int k = extra[j];
            take[k] = (mask >> j) & 1;
            if (take[k]) {
                auto [u, v, w] = e[k];
                if (--b[u] < 0 || --b[v] < 0) {
                    ok = false;
                    break;
                }
                score += w;
            }
        }
        if (!ok)
            continue;
        for (auto t = order.rbegin(); t != order.rend(); ++t) {
            int i = *t;
            gain.clear();
            for (int k : adj[i])
                if (isTree[k] && k != parent[i])
                    gain.push_back(std::max<I>(0, e[k].w - down[other(k, i)]));
            std::sort(gain.begin(), gain.end(), std::greater<I>());
            int used = std::min<int>(b[i], gain.size());
            for (int j = 0; j < used; j++)
                score += gain[j];
            down[i] = !b[i] ? inf : used < b[i] ? 0 : gain[used - 1];
        }
        if (score < best)
            continue;
        for (int i : order) {
            gain.clear();
            if (i != 0)
                gain.push_back(std::max<I>(0, e[parent[i]].w - up[i]));
            for (int k : adj[i])
                if (isTree[k] && k != parent[i])
                    gain.push_back(std::max<I>(0, e[k].w - down[other(k, i)]));
            std::sort(gain.begin(), gain.end(), std::greater<I>());
            for (int k : adj[i])
                if (isTree[k] && k != parent[i]) {
                    int j = other(k, i);
                    I val = std::max<I>(0, e[k].w - down[j]);
                    if (!b[i])
                        up[j] = inf;
                    else if (b[i] >= int(gain.size()))
                        up[j] = 0;
                    else
                        up[j] = gain[b[i] - 1] <= val ? gain[b[i]] : gain[b[i] - 1];
                    take[k] = e[k].w > up[j] + down[j];
                }
        }
        if (score > best) {
            best = score;
            common = take;
        } else
            for (int k = 0; k < m; k++)
                common[k] &= take[k];
    }
    return common;
}

V select(const V &capacity, const Edges &e) {
    int n = capacity.size(), m = e.size();
    V deg(n), state(m, -1);
    for (auto [i, j, w] : e) {
        ++deg[i];
        ++deg[j];
    }
    int overloaded = 0, center = -1;
    for (int i = 0; i < n; i++)
        if (deg[i] > capacity[i]) {
            ++overloaded;
            center = i;
        }
    if (!overloaded || (overloaded == 1 && deg[center] == m)) {
        V w;
        for (auto edge : e)
            w.push_back(edge.w);
        int k = overloaded ? capacity[center] : m;
        if (k < m)
            std::nth_element(w.begin(), w.begin() + k, w.end(), std::greater<int>());
        for (int i = 0; i < m; i++)
            state[i] = (k == m || e[i].w > w[k]);
        return state;
    }
    V active(m), b = capacity;
    std::iota(active.begin(), active.end(), 0);
    peel(b, e, state, active);
    if (active.empty())
        return state;
    std::fill(deg.begin(), deg.end(), 0);
    for (int k : active) {
        ++deg[e[k].i];
        ++deg[e[k].j];
    }
    // Large groups with all vertices still constrained can go directly
    // to the general matching solver, without building a second graph.
    if (int(active.size()) == m && overloaded == n && m - n + 1 > chord_limit) {
        return treeSolve(b, e);
    }
    Adj adj(n);
    for (int k : active)
        for (int i : {e[k].i, e[k].j})
            if (deg[i] > b[i])
                adj[i].push_back(k);
    V done(m), index(n, -1);
    for (int seed : active)
        if (!done[seed]) {
            V part{seed}, limit;
            Edges edges;
            done[seed] = 1;
            auto vertex = [&](int i) {
                int num = limit.size();
                // A nonbinding constraint is replaceable by independent leaves.
                if (deg[i] <= b[i]) {
                    limit.push_back(1);
                    return num;
                }
                if (index[i] < 0) {
                    index[i] = num;
                    limit.push_back(b[i]);
                    for (int k : adj[i])
                        if (!done[k]) {
                            done[k] = 1;
                            part.push_back(k);
                        }
                }
                return index[i];
            };
            for (int z = 0; z < int(part.size()); z++) {
                auto [i, j, w] = e[part[z]];
                edges.push_back({vertex(i), vertex(j), w});
            }
            auto result = treeSolve(limit, edges);
            for (int j = 0; j < int(part.size()); j++)
                state[part[j]] = result[j];
        }
    return state;
}
} // namespace reduced

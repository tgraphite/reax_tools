#pragma once
#include "bm.hpp"
#include <algorithm>
#include <cstdint>
#include <deque>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <vector>
namespace native {
using I = std::int64_t;
using V = std::vector<int>;
struct Seed {
    V mate;
    std::vector<I> price;
};
// Fractional rejection factor by min-cost transshipment on the bipartite
// double cover. Scaled residual costs certify optimality before rounding.
inline Seed fractional(const std::vector<bm::Edge> &edges, const std::vector<I> &w, const V &off) {
    int n = off.size() - 1, m = edges.size(), N = 2 * n;
    V first(N + 1), ex(N);
    for (auto [i, j, weight] : edges) {
        ++first[i + 1];
        ++first[j + 1];
        ++first[i + n + 1];
        ++first[j + n + 1];
    }
    for (int i = 0; i < n; i++)
        ex[i] = -(ex[i + n] = off[i] - off[i + 1]);
    std::partial_sum(first.begin(), first.end(), first.begin());
    V pos = first;
    struct Arc {
        int to, rev;
        I cost;
        bool active;
    };
    std::vector<Arc> arcs(4 * m);
    I mul = 1;
    while (mul <= N)
        mul *= 2;
    I largest = *std::max_element(w.begin(), w.end()),
      offset = *std::min_element(w.begin(), w.end());
    if (largest > std::numeric_limits<I>::max() / (mul * 8))
        return {};
    V dir(2 * m);
    for (int k = 0; k < m; k++) {
        int u = edges[k].i, v = edges[k].j;
        for (int a = 0; a < 2; a++) {
            int l = pos[u]++, r = pos[n + v]++;
            I c = (w[k] - offset) * mul;
            arcs[l] = {n + v, r, c, true};
            arcs[r] = {u, l, -c, false};
            dir[2 * k + a] = l;
            std::swap(u, v);
        }
    }
    std::vector<I> pot(N);
    std::deque<int> q;
    auto push = [&](int u, int k) {
        auto &a = arcs[k];
        a.active = false;
        arcs[a.rev].active = true;
        --ex[u];
        ++ex[a.to];
    };
    I eps = 1;
    while (eps < (largest - offset) * mul)
        eps *= 4;
    for (;;) {
        for (int u = 0; u < N; u++)
            for (int k = first[u]; k < first[u + 1]; k++) {
                auto &a = arcs[k];
                if (a.active && a.cost + pot[u] < pot[a.to])
                    push(u, k);
            }
        for (int u = 0; u < N; u++)
            if (ex[u] > 0)
                q.push_back(u);
        while (!q.empty()) {
            int u = q.front();
            q.pop_front();
            while (ex[u] > 0) {
                I next = std::numeric_limits<I>::min();
                for (int k = first[u]; k < first[u + 1]; k++) {
                    auto &a = arcs[k];
                    if (!a.active)
                        continue;
                    I lim = pot[a.to] - a.cost;
                    if (lim > pot[u]) {
                        push(u, k);
                        if (ex[a.to] == 1)
                            q.push_back(a.to);
                        if (!ex[u])
                            break;
                    } else
                        next = std::max(next, lim);
                }
                if (ex[u]) {
                    if (next == std::numeric_limits<I>::min())
                        throw std::logic_error("cover infeasible");
                    // A cold exact start remains valid if scaled prices grow too large.
                    if (next < std::numeric_limits<I>::min() / 4)
                        return {};
                    pot[u] = next - eps;
                }
            }
        }
        if (eps == 1)
            break;
        eps /= 4;
    }
    // Residual arcs have cost >= -1 in scaled units, hence no negative
    // cycle of length <=N. Repair truncated potentials to exact feasibility.
    V in(N, 1);
    for (int u = 0; u < N; u++) {
        pot[u] /= mul;
        q.push_back(u);
    }
    while (!q.empty()) {
        int u = q.front();
        q.pop_front();
        in[u] = 0;
        for (int k = first[u]; k < first[u + 1]; k++) {
            auto &a = arcs[k];
            if (!a.active)
                continue;
            I limit = pot[u] + a.cost / mul;
            if (pot[a.to] > limit) {
                pot[a.to] = limit;
                if (!in[a.to]) {
                    in[a.to] = 1;
                    q.push_back(a.to);
                }
            }
        }
    }
    Seed out;
    out.mate.assign(off[n], -1);
    out.price.resize(off[n]);
    auto bind = [&](int a, int b) {
        out.mate[a] = b;
        out.mate[b] = a;
    };
    std::vector<I> slot(n);
    V used = off, half(n, -1), next(m);
    for (int i = 0; i < n; i++) {
        slot[i] = pot[n + i] - pot[i] + offset;
        for (int k = off[i]; k < off[i + 1]; k++)
            out.price[k] = 2 * slot[i];
    }
    auto reject = [&](int k) {
        auto [i, j, c] = edges[k];
        if (used[i] >= off[i + 1] || used[j] >= off[j + 1])
            throw std::logic_error("degree excess");
        bind(2 * k, used[i]++);
        bind(2 * k + 1, used[j]++);
    };
    for (int k = 0; k < m; k++) {
        int i = edges[k].i, j = edges[k].j;
        bool a = !arcs[dir[2 * k]].active, b = !arcs[dir[2 * k + 1]].active;
        I reduce = 2 * w[k] - slot[i] - slot[j];
        if ((a || b) && reduce > 0)
            throw std::logic_error("wrong price");
        if ((!a || !b) && reduce < 0)
            throw std::logic_error("wrong price");
        out.price[2 * k] = 2 * (w[k] - slot[i]) - std::max<I>(0, reduce);
        out.price[2 * k + 1] = 2 * (w[k] - slot[j]) - std::max<I>(0, reduce);
        if (a && b)
            reject(k);
        else if (!a && !b)
            bind(2 * k, 2 * k + 1);
        else {
            int u = a ? i : j;
            next[k] = half[u];
            half[u] = k;
        }
    }
    // Singly used edges form Eulerian circuits. Alternating rejections
    // leave one free slot on each odd circuit. Remaining edges are tight.
    for (int i = 0; i < n; i++)
        while (half[i] >= 0) {
            int u = i;
            bool take = false;
            do {
                int k = half[u];
                if (k < 0)
                    throw std::logic_error("unbalanced half edges");
                half[u] = next[k];
                u = edges[k].i ^ edges[k].j ^ u;
                if (take)
                    reject(k);
                else
                    bind(2 * k, 2 * k + 1);
                take = !take;
            } while (u != i);
        }
    return out;
}
} // namespace native

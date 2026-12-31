#pragma once
#include "start.hpp"
#include <algorithm>
#include <cstdint>
#include <limits>
#include <numeric>
#include <string>
#include <utility>
#include <stdexcept>
#include <tuple>
#include <vector>

// Sparse primal-dual perfect matching, Edmonds search forest.
// Dual units are half an integer. All input costs are nonnegative.
namespace native {
using I = std::int64_t;
using V = std::vector<int>;
struct Link {
    int a = -1, b = -1;
    Link reverse() const { return {b, a}; }
};
struct Node {
    int parent = -1, base = -1, label = 0, mark = 0, tree = -1;
    Link pred;
    I price = 0, since = 0;
};
struct Ring {
    V children;
    std::vector<Link> next;
};
struct Event {
    I time;
    int edge, src;
    bool operator<(const Event &z) const { return time > z.time; }
};
class Search {
    using Graph = std::vector<std::tuple<int, int, I>>;
    const Graph &edges;
    int n;
    V start, arcs, owner, mate;
    std::vector<Node> node;
    std::vector<Ring> rings;
    std::vector<I> value;
    std::vector<V> forest;
    V stack, path, freeNodes;
    int stamp = 0;
    I now = 0;
    std::vector<Event> pending;
    static void validate(int line, bool x) {
        if (!x)
            throw std::logic_error("matching invariant failed at " + std::to_string(line));
    }
    void push(Event e) {
        pending.push_back(e);
        std::push_heap(pending.begin(), pending.end());
    }
    int top(int v) {
        int a = owner[v];
        while (node[a].parent >= 0)
            a = node[a].parent;
        return owner[v] = a;
    }
    template <class F> void leaves(int a, F f) {
        if (a < n) {
            f(a);
            return;
        }
        stack.clear();
        stack.push_back(a);
        while (!stack.empty()) {
            int x = stack.back();
            stack.pop_back();
            if (x < n)
                f(x);
            else
                for (int j : rings[x - n].children)
                    stack.push_back(j);
        }
    }
    void scan(int u, bool fromOuter) {
        int a = top(u);
        for (int k = start[u]; k < start[u + 1]; k++) {
            int e = arcs[k];
            auto [i, j, c] = edges[e];
            int v = i ^ j ^ u;
            int b = top(v);
            if (a == b)
                continue;
            if (!fromOuter && node[b].label != 1)
                continue;
            if (node[b].label < 0)
                continue;
            // value of a plus leaf is stored as intercept + time.
            I time = 2 * c - value[u] - value[v];
            if (fromOuter && node[b].label == 1) {
                validate(__LINE__, time % 2 == 0);
                time /= 2;
            }
            validate(__LINE__, time >= now);
            push({time, e, fromOuter ? u : v});
        }
    }
    void activate(int a) {
        leaves(a, [&](int u) { value[u] -= now; });
        leaves(a, [&](int u) { scan(u, true); });
    }
    void label(int a, int sign, Link pred) {
        node[a].label = sign;
        node[a].since = now;
        node[a].pred = pred;
        node[a].tree = pred.a < 0 ? int(forest.size()) - 1 : node[top(pred.a)].tree;
        forest[node[a].tree].push_back(a);
        if (sign == -1 && a >= n)
            push({now + node[a].price, -1, a});
        if (sign == 1)
            activate(a);
    }
    void settle(int a) {
        auto &z = node[a];
        I shift = z.label * (now - z.since);
        z.price += shift;
        if (z.label < 0)
            leaves(a, [&](int u) { value[u] += shift; });
        z.label = 0;
    }
    int ancestor(int a) {
        int x = node[a].pred.a;
        return x < 0 ? -1 : top(x);
    }
    int meet(int a, int b) {
        ++stamp;
        for (;;) {
            if (a >= 0) {
                if (node[a].mark == stamp)
                    return a;
                node[a].mark = stamp;
                a = ancestor(a);
            }
            std::swap(a, b);
        }
    }
    void shrink(Link bridge) {
        int a = top(bridge.a), b = top(bridge.b), l = meet(a, b);
        Ring ring;
        for (int u = a; u != l; u = ancestor(u)) {
            ring.children.push_back(u);
            ring.next.push_back(node[u].pred);
        }
        ring.children.push_back(l);
        std::reverse(ring.children.begin(), ring.children.end());
        std::reverse(ring.next.begin(), ring.next.end());
        ring.next.push_back(bridge);
        for (int v = b; v != l; v = ancestor(v)) {
            ring.children.push_back(v);
            ring.next.push_back(node[v].pred.reverse());
        }
        validate(__LINE__, ring.children.size() % 2 == 1);
        int id = node.size();
        Node z;
        z.base = node[l].base;
        z.pred = node[l].pred;
        z.label = 1;
        z.since = now;
        z.tree = node[l].tree;
        node.push_back(z);
        forest[z.tree].push_back(id);
        rings.push_back(std::move(ring));
        auto &parts = rings.back().children;
        path.clear();
        for (int x : parts) {
            if (node[x].label < 0)
                path.push_back(x);
            settle(x);
            node[x].parent = id;
        }
        // Only the former minus children are newly outer. All internal
        // edges are hidden before any new boundary events are scheduled.
        for (int x : path)
            activate(x);
    }
    int child(int a, int u) const {
        while (node[u].parent != a) {
            u = node[u].parent;
            validate(__LINE__, u >= 0);
        }
        return u;
    }
    void bind(int a, int b, Link e) {
        node[a].base = e.a;
        node[b].base = e.b;
        mate[e.a] = e.b;
        mate[e.b] = e.a;
    }
    // Set the unique exposed child; the remaining even path has a forced pairing.
    int open(int a) {
        auto &r = rings[a - n];
        auto &c = r.children;
        int len = c.size(), root = child(a, node[a].base);
        int j = std::find(c.begin(), c.end(), root) - c.begin();
        validate(__LINE__, j < len);
        for (int x : c)
            node[x].parent = -1;
        node[root].base = node[a].base;
        for (int k = 1; k < len; k += 2) {
            int i = (j + k) % len;
            bind(c[i], c[(i + 1) % len], r.next[i]);
        }
        return j;
    }
    void expand(int a) {
        auto &ring = rings[a - n];
        auto &c = ring.children;
        Link enter = node[a].pred;
        int x = child(a, enter.b);
        settle(a);
        validate(__LINE__, !node[a].price);
        int j = open(a), len = c.size();
        node[a].parent = -2;
        for (int part : c)
            leaves(part, [&](int u) { owner[u] = part; });
        int i = std::find(c.begin(), c.end(), x) - c.begin();
        int dir = ((j - i + len) % len) % 2 == 0 ? 1 : -1;
        int sign = -1;
        for (;;) {
            label(c[i], sign, enter);
            if (i == j)
                break;
            int h = (i + dir + len) % len;
            enter = dir > 0 ? ring.next[i] : ring.next[h].reverse();
            i = h;
            sign = -sign;
        }
        for (int part : c)
            if (!node[part].label)
                leaves(part, [&](int u) { scan(u, false); });
        ring = Ring{};
    }
    void flip(int a) {
        for (;;) {
            int inner = ancestor(a);
            if (inner < 0)
                return;
            auto edge = node[inner].pred;
            a = top(edge.a);
            bind(a, inner, edge);
        }
    }
    void retire(int tree) {
        for (int a : forest[tree])
            if (node[a].label && node[a].tree == tree) {
                if (node[a].label == 1)
                    leaves(a, [&](int u) {
                        value[u] += now;
                        owner[u] = a;
                    });
                settle(a);
                freeNodes.push_back(a);
            }
        forest[tree].clear();
    }
    void augment(int a, int b, Link e) {
        bind(a, b, e);
        flip(a);
        flip(b);
        freeNodes.clear();
        retire(node[a].tree);
        retire(node[b].tree);
        for (int z : freeNodes)
            leaves(z, [&](int u) { scan(u, false); });
    }
    void stage() {
        for (int i = 0; i < n; i++)
            if (mate[i] < 0) {
                forest.emplace_back();
                label(i, 1, {});
            }
        int left = forest.size();
        if (!left)
            return;
        while (!pending.empty()) {
            std::pop_heap(pending.begin(), pending.end());
            auto [time, e, u] = pending.back();
            pending.pop_back();
            if (e < 0) {
                if (node[u].label == -1 && node[u].since + node[u].price == time) {
                    now = time;
                    expand(u);
                }
                continue;
            }
            auto [i, j, c] = edges[e];
            int v = i ^ j ^ u;
            int a = top(u), b = top(v);
            if (a == b || node[a].label != 1 || node[b].label < 0)
                continue;
            if (value[u] + value[v] + (1 + node[b].label) * time != 2 * c)
                continue;
            now = time;
            if (node[b].label == 1) {
                if (node[a].tree == node[b].tree)
                    shrink({u, v});
                else {
                    augment(a, b, {u, v});
                    left -= 2;
                    if (!left)
                        return;
                }
            } else {
                int x = node[b].base, y = mate[x];
                validate(__LINE__, y >= 0);
                label(b, -1, {u, v});
                label(top(y), 1, {x, y});
            }
        }
        throw std::runtime_error("no perfect matching");
    }

  public:
    Search(int N, const Graph &g, Seed seed)
        : edges(g), n(N), start(n + 1), arcs(2 * g.size()), owner(n), mate(n, -1), node(n),
          value(n) {
        for (auto [i, j, w] : edges) {
            ++start[i + 1];
            ++start[j + 1];
        }
        std::partial_sum(start.begin(), start.end(), start.begin());
        V pos = start;
        for (int k = 0; k < int(g.size()); k++) {
            auto [u, v, w] = g[k];
            arcs[pos[u]++] = k;
            arcs[pos[v]++] = k;
        }
        if (!seed.mate.empty()) {
            mate = std::move(seed.mate);
            value = std::move(seed.price);
            for (int u = 0; u < n; u++) {
                owner[u] = node[u].base = u;
                node[u].price = value[u];
            }
            return;
        }
        for (int u = 0; u < n; u++) {
            owner[u] = node[u].base = u;
            if (mate[u] >= 0)
                continue;
            I best = std::numeric_limits<I>::max();
            int z = -1;
            for (int k = start[u]; k < start[u + 1]; k++) {
                auto [a, b, w] = g[arcs[k]];
                int v = a ^ b ^ u;
                I cost = 2 * w - value[v];
                if (cost < best || (cost == best && mate[v] < 0)) {
                    best = cost;
                    z = v;
                }
            }
            validate(__LINE__, z >= 0);
            node[u].price = value[u] = best;
            if (mate[z] < 0) {
                mate[u] = z;
                mate[z] = u;
            }
        }
    }
    void run(V &result, V &parents, std::vector<I> &prices) {
        stage();
        // Emit active children before parents for the independent verifier.
        V id(node.size(), -1);
        for (int i = 0; i < int(node.size()); i++)
            if (node[i].parent != -2) {
                id[i] = prices.size();
                prices.push_back(node[i].price);
            }
        for (auto &z : node)
            if (z.parent != -2)
                parents.push_back(z.parent < 0 ? -1 : id[z.parent]);
        for (int i = int(node.size()) - 1; i >= n; i--)
            if (node[i].parent != -2)
                open(i);
        result = std::move(mate);
    }
};
} // namespace native

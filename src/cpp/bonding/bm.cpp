#include "bm.hpp"
#include "matching.hpp"
#include <algorithm>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <string>
namespace bm {
using I = int64_t;
using V = std::vector<int>;
using W = std::vector<I>;
using Edges = std::vector<Edge>;

static void verify(int line, bool ok) {
    if (!ok)
        throw std::runtime_error("inconsistent b-matching certificate " + std::to_string(line));
}
struct Proof {
    V x, tight;
    bool full;
};
// If eq, demand d-b rejected incidences at each vertex. Otherwise leave
// unused selection slots available via an even-parity chain.

static Proof mwpm(const V &b, const Edges &es, const W &w, bool eq, bool primary = false) {
    if (es.size() > size_t(std::numeric_limits<int>::max() / 16) ||
        b.size() > size_t(std::numeric_limits<int>::max() / 2 - 1))
        throw std::length_error("graph exceeds integer indexing");
    const int n = b.size(), m = es.size();
    V d(n), off(n + 1);
    for (auto e : es) {
        ++d[e.i];
        ++d[e.j];
    }
    off[0] = 2 * m;
    for (int i = 0; i < n; i++) {
        int k = eq ? d[i] - b[i] : std::min(b[i], d[i]);
        verify(__LINE__, k >= 0);
        off[i + 1] = off[i] + k;
    }
    std::vector<std::tuple<int, int, I>> g;
    size_t count = m;
    for (int i = 0; i < n; i++)
        count += size_t(d[i]) * (off[i + 1] - off[i]);
    count += eq ? 0 : size_t(4) * (off[n] - 2 * m + 1);
    if (count > size_t(std::numeric_limits<int>::max() / 2))
        throw std::length_error("auxiliary graph exceeds integer indexing");
    g.reserve(count);
    for (int k = 0; k < m; k++) {
        g.emplace_back(2 * k, 2 * k + 1, eq ? 0 : 2 * w[k]);
        for (int t : {0, 1}) {
            int v = t ? es[k].j : es[k].i;
            for (int a = off[v]; a < off[v + 1]; a++)
                g.emplace_back(2 * k + t, a, eq ? w[k] : 0);
        }
    }
    int N = off[n];
    if (!eq) {
        N += N % 2;
        int right = -1, end = N;
        for (int v = 2 * m; v < end; v++) {
            if (right >= 0)
                g.emplace_back(v, right, 0);
            if (v + 1 < end) {
                int a = N++, z = N++;
                g.emplace_back(a, z, 0);
                g.emplace_back(v, a, 0);
                if (right >= 0)
                    g.emplace_back(right, a, 0);
                right = z;
            }
        }
    }
    verify(__LINE__, N % 2 == 0);
    V mate, p;
    W dual;
    native::Seed seed;
    // Only the primary regular problem benefits from the fractional start.
    if (eq && primary && m >= 100)
        seed = native::fractional(es, w, off);
    native::Search(N, g, std::move(seed)).run(mate, p, dual);
    for (int i = 0; i < N; i++)
        verify(__LINE__, mate[i] >= 0 && mate[i] < N && mate[mate[i]] == i && mate[i] != i);
    int l = p.size();
    verify(__LINE__, l >= N);
    V size(l);
    W price(l);
    I lower4 = 0;
    for (int i = 0; i < l; i++) {
        int parent = p[i];
        I y = dual[i] * 2;
        verify(__LINE__, parent == -1 || (parent > i && parent >= N && parent < l));
        price[i] = y;
        lower4 += y;
        if (i < N)
            size[i] = 1;
        else
            verify(__LINE__, y >= 0 && size[i] % 2 == 1);
        if (parent != -1)
            size[parent] += size[i];
    }
    for (int i = l - 1; i >= 0; i--)
        if (p[i] >= 0)
            price[i] += price[p[i]];
    V tight(m);
    I primal = 0, found = 0;
    for (auto [i, j, c] : g) {
        int a = i, z = j;
        while (a >= 0 && z >= 0 && a != z) {
            if (a < z)
                a = p[a];
            else
                z = p[z];
        }
        I slack = I(4) * c - price[i] - price[j] + (a == z && a >= 0 ? 2 * price[a] : 0);
        verify(__LINE__, slack >= 0);
        if (mate[i] == j) {
            primal += c;
            ++found;
        }
        if (i < 2 * m && !slack)
            tight[i / 2] |= j < 2 * m ? 1 : (2 << (i % 2));
    }
    verify(__LINE__, 2 * found == N && 4 * primal == lower4);
    V x(m);
    bool full = eq;
    I cost = 0;
    for (int i = 0; i < m; i++) {
        x[i] = (mate[2 * i] == 2 * i + 1) == eq;
        if (!x[i])
            cost += 2 * w[i];
        if (price[2 * i] >= 4 * w[i] || price[2 * i + 1] >= 4 * w[i])
            full = false;
    }
    verify(__LINE__, cost == primal);
    return {std::move(x), std::move(tight), full};
}
static I score(const V &x, const Edges &es) {
    I z = 0;
    for (int k = 0; k < int(es.size()); k++)
        if (x[k])
            z += es[k].w;
    return z;
}
// Penalize q chosen edges by one after scaling the objective by q+1.
// Any optimum omitting a target improves the tie-break. Repeat until none can.
// Multiple slot/chain realizations of a single physical edge set are invisible.
static void classify(const V &b, const Edges &es, bool eq, const V &base, V &status) {
    int m = es.size();
    I best = score(base, es);
    I sum = 0;
    for (auto e : es)
        sum += e.w;
    int limit = std::min<I>(m, (I(1) << 56) / (sum + m) - 1);
    verify(__LINE__, limit > 0);
    W w(m);
    while (true) {
        V target;
        for (int k = 0; k < m && int(target.size()) < limit; k++)
            if (status[k] < 0 && base[k])
                target.push_back(k);
        if (target.empty())
            break;
        for (int i = 0; i < m; i++)
            w[i] = I(es[i].w) * (target.size() + 1);
        for (int k : target)
            --w[k];
        auto alt = mwpm(b, es, w, eq);
        verify(__LINE__, score(alt.x, es) == best);
        bool changed = false;
        for (int k : target)
            if (alt.x[k] != base[k]) {
                changed = true;
                status[k] = 0;
            }
        if (!changed)
            for (int k : target)
                status[k] = base[k];
    }
}
static V core(const V &b, const Edges &es, Stats &st) {
    int n = b.size(), m = es.size();
    V d(n);
    W w;
    for (auto e : es) {
        d[e.i]++;
        d[e.j]++;
        w.push_back(e.w);
    }
    // Even regular graphs admit an even regular factor via 2-factorization.
    bool eq = m >= 100 && d[0] % 2 == 0 && b[0] % 2 == 0 && b[0] < d[0];
    for (int i = 1; i < n; i++)
        if (d[i] != d[0] || b[i] != b[0])
            eq = false;
    auto z = mwpm(b, es, w, eq, true);
    if (eq && !z.full) {
        eq = false;
        z = mwpm(b, es, w, false);
    }
    st.saturated = eq;
    st.optimum += score(z.x, es);
    V status(m, -1);
    for (int k = 0; k < m; k++)
        if (z.tight[k] != 7)
            status[k] = z.x[k];
    if (!eq) {
        classify(b, es, false, z.x, status);
        return status;
    }
    // The strict dual bound has proved saturation for all optimal assignments.
    // A single forced rejection/selection can force more via degree equalities.
    V left = b, deg(n);
    std::vector<V> adj(n);
    for (int k = 0; k < m; k++)
        for (int i : {es[k].i, es[k].j}) {
            if (status[k] < 0) {
                deg[i]++;
                adj[i].push_back(k);
            } else
                left[i] -= status[k];
        }
    V q;
    auto enqueue = [&](int v) {
        if (deg[v] && (left[v] == 0 || left[v] == deg[v]))
            q.push_back(v);
    };
    for (int i = 0; i < n; i++)
        enqueue(i);
    while (!q.empty()) {
        int i = q.back();
        q.pop_back();
        for (int k : adj[i])
            if (status[k] < 0) {
                verify(__LINE__, z.x[k] == (left[i] > 0));
                status[k] = z.x[k];
                for (int j : {es[k].i, es[k].j}) {
                    --deg[j];
                    left[j] -= status[k];
                    enqueue(j);
                }
            }
    }
    V idx, base;
    Edges rest;
    for (int k = 0; k < m; k++)
        if (status[k] < 0) {
            idx.push_back(k);
            base.push_back(z.x[k]);
            rest.push_back(es[k]);
        }
    if (!idx.empty()) {
        V s(idx.size(), -1);
        classify(left, rest, true, base, s);
        for (int i = 0; i < int(idx.size()); i++)
            status[idx[i]] = s[i];
    }
    return status;
}
static V local(V b, const Edges &es, Stats &st) {
    int n = b.size(), m = es.size();
    V deg(n);
    for (auto e : es) {
        ++deg[e.i];
        ++deg[e.j];
    }
    int count = 0, center = -1;
    for (int i = 0; i < n; i++)
        if (deg[i] > b[i]) {
            ++count;
            center = i;
        }
    V result(m, 1);
    if (!count) {
        st.optimum += score(result, es);
        return result;
    }
    if (count == 1 && deg[center] == m) {
        V idx(m);
        std::iota(idx.begin(), idx.end(), 0);
        std::sort(idx.begin(), idx.end(), [&](int i, int j) { return es[i].w > es[j].w; });
        int k = b[center];
        for (int j = 0; j < k; j++)
            st.optimum += es[idx[j]].w;
        for (int j = k; j < m; j++)
            result[idx[j]] = 0;
        if (k > 0 && es[idx[k - 1]].w == es[idx[k]].w)
            for (int i : idx)
                if (es[i].w == es[idx[k]].w)
                    result[i] = 0;
        return result;
    }
    if (m <= 12) {
        I best = -1;
        int common = 0;
        auto dfs = [&](auto &&self, int k, I value, int mask) -> void {
            if (k == m) {
                if (value > best) {
                    best = value;
                    common = mask;
                } else if (value == best) {
                    common &= mask;
                }
                return;
            }
            auto [i, j, w] = es[k];
            if (b[i] > 0 && b[j] > 0) {
                --b[i];
                --b[j];
                self(self, k + 1, value + w, mask | (1 << k));
                ++b[i];
                ++b[j];
            }
            self(self, k + 1, value, mask);
        };
        dfs(dfs, 0, 0, 0);
        st.optimum += best;
        for (int k = 0; k < m; k++)
            result[k] = common >> k & 1;
        return result;
    }
    return core(b, es, st);
}
V solve(const V &b, const Edges &es, Stats &st) {
    auto r = local(b, es, st);
    // Unselected edges of the first optimum are never in the intersection.
    for (int &v : r)
        v = (v == 1);
    V usage(b.size());
    for (int k = 0; k < int(es.size()); k++) {
        if (r[k] == 1) {
            usage[es[k].i]++;
            usage[es[k].j]++;
        }
    }
    for (int i = 0; i < int(b.size()); ++i)
        verify(__LINE__, usage[i] <= b[i]);
    return r;
}
} // namespace bm

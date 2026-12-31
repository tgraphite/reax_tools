// Independent exhaustive oracle, edge and vertex permutations, idempotence.
#include "bm.hpp"
#include "reduce.hpp"
#ifdef NDEBUG
#undef NDEBUG
#endif
#include <algorithm>
#include <cassert>
#include <iostream>
#include <numeric>
#include <random>
using namespace std;
using V = vector<int>;
using E = vector<bm::Edge>;
mt19937 rng(1729);
int tie = 0;
void verify(V b, E e, long long best, V want) {
    int n = b.size(), m = e.size();
    V p(n), idx(m);
    iota(p.begin(), p.end(), 0);
    iota(idx.begin(), idx.end(), 0);
    for (int run = 0; run < 3; run++) {
        V bp(n);
        for (int i = 0; i < n; i++)
            bp[p[i]] = b[i];
        E ep;
        for (int j : idx) {
            auto [u, v, w] = e[j];
            if (rng() % 2)
                swap(u, v);
            ep.push_back({p[u], p[v], w});
        }
        bm::Stats stats;
        auto direct = bm::solve(bp, ep, stats);
        auto reduced = reduced::select(bp, ep);
        assert(stats.optimum == best);
        assert(direct == reduced);
        E forced;
        if (run == 0)
            tie += find(want.begin(), want.end(), 2) != want.end();
        for (int i = 0; i < m; ++i) {
            assert(direct[i] == (want[idx[i]] == 1));
            if (direct[i])
                forced.push_back(ep[i]);
        }
        assert(reduced::select(bp, forced) == V(forced.size(), 1));
        shuffle(p.begin(), p.end(), rng);
        shuffle(idx.begin(), idx.end(), rng);
    }
}
void brute(const V &b, const E &e) {
    int m = e.size(), meet = 0, join = 0;
    long long best = -1;
    V d(b.size());
    for (int mask = 0; mask < (1 << m); mask++) {
        fill(d.begin(), d.end(), 0);
        long long val = 0;
        bool ok = true;
        for (int a = mask; a; a &= a - 1) {
            int bit = 0;
            while (!(a & (1 << bit)))
                ++bit;
            auto [u, v, w] = e[bit];
            if (++d[u] > b[u] || ++d[v] > b[v]) {
                ok = false;
                break;
            }
            val += w;
        }
        if (!ok)
            continue;
        if (val > best) {
            meet = join = mask;
            best = val;
        } else if (val == best) {
            meet &= mask;
            join |= mask;
        }
    }
    V want(m);
    for (int k = 0; k < m; k++)
        want[k] = (meet >> k & 1) ? 1 : (join >> k & 1) ? 2 : 0;
    verify(b, e, best, want);
}
int main() {
    for (int it = 0; it < 1200; it++) {
        int n = 6 + rng() % 6;
        V b(n);
        for (int &v : b)
            v = (it % 5 ? 1 : 0) + rng() % 5;
        E e;
        for (int i = 0; i < n; i++)
            for (int j = 0; j < i; j++)
                e.push_back({i, j, it % 3 ? 1 + int(rng() % 4) : 999990 + int(rng() % 10)});
        shuffle(e.begin(), e.end(), rng);
        e.resize(min((int)e.size(), (it % 4 ? 13 : 1) + int(rng() % (it % 4 ? 5 : 12))));
        brute(b, e);
    }
    cout << "oracle 1200, tied " << tie << endl;
    // Capacity 2 on K5. Compare a fully symmetric case and a case in which
    // forcing a 2-factor would discard a heavy edge on the first four vertices.
    for (bool heavy : {false, true}) {
        V b(50, 2), want;
        E e;
        for (int h = 0; h < 50; h += 5)
            for (int i = 0; i < 5; i++)
                for (int j = 0; j < i; j++) {
                    e.push_back({h + i, h + j, (heavy && i != 4) ? 100 : 1});
                    want.push_back((heavy && i == 4) ? 0 : 2);
                }
        bm::Stats s;
        bm::solve(b, e, s);
        assert(s.saturated == !heavy);
        verify(b, e, heavy ? 4000 : 50, want);
    }
    // A connected, even-regular graph with many tied physical solutions.
    V b(60, 2);
    E e;
    for (int i = 0; i < 60; i++)
        for (int j : {1, 2})
            e.push_back({i, (i + j) % 60, 1000000});
    verify(b, e, 60000000, V(120, 2));
    // Single center with a tie across the capacity boundary.
    verify({2, 1, 1, 1, 1}, {{0, 1, 4}, {0, 2, 3}, {0, 3, 3}, {0, 4, 1}}, 7, {1, 2, 2, 0});
    // Two cycles coupled only by a shared atom at capacity 1.
    brute({1, 1, 1, 1, 1}, {{0, 1, 1}, {1, 2, 1}, {2, 0, 1}, {0, 3, 1}, {3, 4, 1}, {4, 0, 1}});
    // Three odd blocks sharing a single capacity. This exercises the block DP.
    brute({1, 1, 1, 1, 1, 1, 1}, {{0, 1, 1},
                                  {1, 2, 1},
                                  {2, 0, 1},
                                  {0, 3, 1},
                                  {3, 4, 1},
                                  {4, 0, 1},
                                  {0, 5, 1},
                                  {5, 6, 1},
                                  {6, 0, 1}});
    cout << "6 structured cases passed. Original and two permutations and projection checked."
         << endl;
}

#include "smiles.h"

#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <limits>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>

namespace reax_smiles {
namespace {

std::uint64_t fnv1a64(const std::string& text) {
    std::uint64_t hash = 1469598103934665603ULL;
    for (unsigned char ch : text) {
        hash ^= static_cast<std::uint64_t>(ch);
        hash *= 1099511628211ULL;
    }
    return hash;
}

std::string normalize_symbol(const std::string& element) {
    if (element.empty()) return "*";
    if (element.size() == 1) {
        char c = element[0];
        if (c == 'X' || c == 'x') return "*";
        char up = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        return std::string(1, up);
    }
    std::string out = element;
    out[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(out[0])));
    for (std::size_t i = 1; i < out.size(); ++i) {
        out[i] = static_cast<char>(std::tolower(static_cast<unsigned char>(out[i])));
    }
    return out;
}

struct HGraph {
    int n = 0;
    std::vector<std::string> element;
    std::vector<int> charge;
    std::vector<int> hcount;
    std::vector<std::vector<int>> adj;
    std::vector<int> degree;
};

struct SmallSig {
    int self = 0;
    int deg = 0;
    int inline_nb[8];
    std::vector<int> overflow_nb;

    const int* nb_data() const noexcept {
        return overflow_nb.empty() ? inline_nb : overflow_nb.data();
    }

    bool operator<(const SmallSig& other) const noexcept {
        if (self != other.self) return self < other.self;
        const int min_d = (deg < other.deg) ? deg : other.deg;
        const int* a = nb_data();
        const int* b = other.nb_data();
        for (int i = 0; i < min_d; ++i) {
            if (a[i] != b[i]) return a[i] < b[i];
        }
        return deg < other.deg;
    }

    bool operator==(const SmallSig& other) const noexcept {
        if (self != other.self || deg != other.deg) return false;
        const int* a = nb_data();
        const int* b = other.nb_data();
        for (int i = 0; i < deg; ++i) {
            if (a[i] != b[i]) return false;
        }
        return true;
    }
};

std::vector<int> initial_colors(const HGraph& graph) {
    const int n = graph.n;
    std::vector<int> colors(n, 0);
    if (n <= 1) return colors;

    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        if (graph.element[a] != graph.element[b]) return graph.element[a] < graph.element[b];
        if (graph.hcount[a] != graph.hcount[b]) return graph.hcount[a] < graph.hcount[b];
        return graph.degree[a] < graph.degree[b];
    });

    int cls = 0;
    colors[order[0]] = 0;
    for (int i = 1; i < n; ++i) {
        const int prev = order[i - 1];
        const int curr = order[i];
        if (graph.element[curr] != graph.element[prev] ||
            graph.hcount[curr] != graph.hcount[prev] ||
            graph.degree[curr] != graph.degree[prev]) {
            ++cls;
        }
        colors[curr] = cls;
    }
    return colors;
}

std::vector<int> refine(const HGraph& graph,
                        std::vector<int> colors,
                        std::size_t max_rounds,
                        bool& ok) {
    ok = true;
    const int n = graph.n;
    if (n <= 1) return colors;

    std::vector<SmallSig> signatures(n);
    std::vector<int> order(n);
    std::vector<int> next(n);

    for (std::size_t round = 0; round < max_rounds; ++round) {
        int old_k = 0;
        for (int v = 0; v < n; ++v) {
            if (colors[v] >= old_k) old_k = colors[v] + 1;
        }
        if (old_k == n) return colors;

        for (int v = 0; v < n; ++v) {
            auto& sig = signatures[v];
            sig.self = colors[v];
            const auto& adj_v = graph.adj[v];
            const int d = static_cast<int>(adj_v.size());
            sig.deg = d;
            if (d <= 8) {
                sig.overflow_nb.clear();
                for (int i = 0; i < d; ++i) sig.inline_nb[i] = colors[adj_v[i]];
                if (d > 1) std::sort(sig.inline_nb, sig.inline_nb + d);
            } else {
                sig.overflow_nb.resize(d);
                for (int i = 0; i < d; ++i) sig.overflow_nb[i] = colors[adj_v[i]];
                std::sort(sig.overflow_nb.begin(), sig.overflow_nb.end());
            }
        }

        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](int a, int b) {
            return signatures[a] < signatures[b];
        });

        int new_k = 1;
        next[order[0]] = 0;
        for (int i = 1; i < n; ++i) {
            if (!(signatures[order[i]] == signatures[order[i - 1]])) ++new_k;
            next[order[i]] = new_k - 1;
        }

        bool stable = (new_k == old_k);
        colors.swap(next);
        if (stable) return colors;
    }

    ok = false;
    return colors;
}

inline void append_atom_token(std::string& out, const HGraph& graph, int v) {
    out.push_back('[');
    out += graph.element[v];
    const int chg = graph.charge[v];
    if (chg > 0) {
        out.push_back('+');
        if (chg > 1) out += std::to_string(chg);
    } else if (chg < 0) {
        out.push_back('-');
        if (chg < -1) out += std::to_string(-chg);
    }
    out.push_back(']');
}

inline void append_ring_symbol(std::string& out, int number) {
    if (number <= 9) {
        out.push_back(static_cast<char>('0' + number));
    } else {
        out.push_back('%');
        out += std::to_string(number);
    }
}

std::string write_component(const HGraph& graph, const std::vector<int>& order) {
    const int n = graph.n;
    std::vector<int> rank(n, 0);
    for (int i = 0; i < n; ++i) rank[order[i]] = i;

    std::vector<std::vector<int>> adj_by_rank(n);
    for (int v = 0; v < n; ++v) {
        adj_by_rank[v] = graph.adj[v];
        if (adj_by_rank[v].size() > 1) {
            std::sort(adj_by_rank[v].begin(), adj_by_rank[v].end(),
                      [&](int a, int b) { return rank[a] < rank[b]; });
        }
    }

    std::vector<int> parent(n, -1);
    std::vector<char> visited(n, 0);
    std::vector<std::vector<int>> children(n);
    std::vector<std::pair<int, std::size_t>> stack;
    stack.reserve(n);
    int root = order[0];
    visited[root] = 1;
    stack.push_back({root, 0});
    while (!stack.empty()) {
        int v = stack.back().first;
        std::size_t& next = stack.back().second;
        if (next < adj_by_rank[v].size()) {
            int u = adj_by_rank[v][next++];
            if (!visited[u]) {
                visited[u] = 1;
                parent[u] = v;
                children[v].push_back(u);
                stack.push_back({u, 0});
            }
        } else {
            stack.pop_back();
        }
    }

    std::vector<std::pair<int, int>> ring_edges;
    for (int v = 0; v < n; ++v) {
        for (int u : graph.adj[v]) {
            if (rank[v] < rank[u] && parent[u] != v && parent[v] != u) {
                ring_edges.emplace_back(v, u);
            }
        }
    }

    std::vector<std::vector<int>> ring_at;
    if (!ring_edges.empty()) {
        std::sort(ring_edges.begin(), ring_edges.end(), [&](const auto& a, const auto& b) {
            if (rank[a.first] != rank[b.first]) return rank[a.first] < rank[b.first];
            return rank[a.second] < rank[b.second];
        });
        ring_at.resize(n);
        for (std::size_t i = 0; i < ring_edges.size(); ++i) {
            int number = static_cast<int>(i) + 1;
            ring_at[ring_edges[i].first].push_back(number);
            ring_at[ring_edges[i].second].push_back(number);
        }
        for (int v = 0; v < n; ++v) {
            if (ring_at[v].size() > 1) std::sort(ring_at[v].begin(), ring_at[v].end());
        }
    }

    std::string out;
    out.reserve(static_cast<std::size_t>(n) * 10);
    auto emit = [&](auto&& self, int v) -> void {
        append_atom_token(out, graph, v);
        if (!ring_at.empty()) {
            for (int number : ring_at[v]) append_ring_symbol(out, number);
        }
        for (int i = 0; i < graph.hcount[v]; ++i) out += "([H])";
        const auto& ch = children[v];
        for (std::size_t i = 0; i + 1 < ch.size(); ++i) {
            out.push_back('(');
            self(self, ch[i]);
            out.push_back(')');
        }
        if (!ch.empty()) self(self, ch.back());
    };
    emit(emit, root);
    return out;
}

struct SearchContext {
    std::size_t leaves = 0;
    bool ok = true;
    std::string error;
};

std::string individualise(const HGraph& graph,
                          const std::vector<int>& colors,
                          const Options& options,
                          SearchContext& context) {
    if (!context.ok) return "";

    const int n = graph.n;
    int k = 0;
    for (int v = 0; v < n; ++v) {
        if (colors[v] >= k) k = colors[v] + 1;
    }
    if (k == n) {
        if (++context.leaves > options.max_ir_leaves) {
            context.ok = false;
            context.error = "individualisation budget exceeded";
            return "";
        }
        std::vector<int> order(n, 0);
        for (int v = 0; v < n; ++v) order[colors[v]] = v;
        return write_component(graph, order);
    }

    std::vector<int> cell_size(k, 0);
    for (int v = 0; v < n; ++v) cell_size[colors[v]]++;

    int chosen_color = -1;
    int chosen_size = std::numeric_limits<int>::max();
    for (int c = 0; c < k; ++c) {
        if (cell_size[c] <= 1) continue;
        if (cell_size[c] < chosen_size) {
            chosen_color = c;
            chosen_size = cell_size[c];
        }
    }
    if (chosen_color < 0) {
        context.ok = false;
        context.error = "internal partition error";
        return "";
    }
    if (static_cast<std::size_t>(chosen_size) > options.max_cell) {
        context.ok = false;
        context.error = "individualisation cell too large";
        return "";
    }

    std::string best;
    for (int v = 0; v < n; ++v) {
        if (colors[v] != chosen_color) continue;
        std::vector<int> next_colors = colors;
        next_colors[v] = k;
        bool refined_ok = true;
        next_colors = refine(graph, std::move(next_colors), options.max_refine_rounds, refined_ok);
        if (!refined_ok) {
            context.ok = false;
            context.error = "colour refinement budget exceeded";
            return "";
        }
        std::string candidate = individualise(graph, next_colors, options, context);
        if (!context.ok) return "";
        if (best.empty() || candidate < best) best = std::move(candidate);
    }
    return best;
}

std::vector<int> component_of(const HGraph& graph, int& component_count) {
    std::vector<int> component(graph.n, -1);
    int next = 0;
    std::vector<int> stack;
    stack.reserve(graph.n);
    for (int start = 0; start < graph.n; ++start) {
        if (component[start] != -1) continue;
        stack.push_back(start);
        component[start] = next;
        while (!stack.empty()) {
            int v = stack.back();
            stack.pop_back();
            for (int u : graph.adj[v]) {
                if (component[u] == -1) {
                    component[u] = next;
                    stack.push_back(u);
                }
            }
        }
        ++next;
    }
    component_count = next;
    return component;
}

HGraph subgraph(const HGraph& graph, const std::vector<int>& vertices) {
    HGraph out;
    out.n = static_cast<int>(vertices.size());
    std::vector<int> local(graph.n, -1);
    for (int i = 0; i < out.n; ++i) local[vertices[i]] = i;
    out.element.resize(out.n);
    out.charge.resize(out.n);
    out.hcount.resize(out.n);
    out.adj.resize(out.n);
    out.degree.resize(out.n);
    for (int i = 0; i < out.n; ++i) {
        int v = vertices[i];
        out.element[i] = graph.element[v];
        out.charge[i] = graph.charge[v];
        out.hcount[i] = graph.hcount[v];
    }
    for (int i = 0; i < out.n; ++i) {
        int v = vertices[i];
        for (int u : graph.adj[v]) {
            int lu = local[u];
            if (lu >= 0) out.adj[i].push_back(lu);
        }
        if (out.adj[i].size() > 1) {
            std::sort(out.adj[i].begin(), out.adj[i].end());
            out.adj[i].erase(std::unique(out.adj[i].begin(), out.adj[i].end()), out.adj[i].end());
        }
        out.degree[i] = static_cast<int>(out.adj[i].size());
    }
    return out;
}

bool build_h_suppressed(const std::vector<Atom>& atoms,
                        const std::vector<Bond>& bonds,
                        HGraph& graph,
                        std::string& error) {
    const int n_full = static_cast<int>(atoms.size());
    if (n_full <= 0) {
        error = "empty atom list";
        return false;
    }

    std::vector<std::vector<int>> full_adj(n_full);
    for (const auto& bond : bonds) {
        if (bond.i < 0 || bond.j < 0 || bond.i >= n_full || bond.j >= n_full) {
            error = "bond index out of range";
            return false;
        }
        if (bond.i == bond.j) {
            error = "self bond";
            return false;
        }
        int a = bond.i, b = bond.j;
        bool dup = false;
        for (int nb : full_adj[a]) {
            if (nb == b) { dup = true; break; }
        }
        if (dup) continue;
        full_adj[a].push_back(b);
        full_adj[b].push_back(a);
    }

    std::vector<std::string> symbol(n_full);
    for (int i = 0; i < n_full; ++i) symbol[i] = normalize_symbol(atoms[i].element);

    std::vector<char> keep(n_full, 1);
    std::vector<int> hcount(n_full, 0);
    for (int i = 0; i < n_full; ++i) {
        if (symbol[i].size() == 1 && symbol[i][0] == 'H' && full_adj[i].size() == 1) {
            int neighbour = full_adj[i][0];
            if (!(symbol[neighbour].size() == 1 && symbol[neighbour][0] == 'H')) {
                keep[i] = 0;
                hcount[neighbour] += 1;
            }
        }
    }

    std::vector<int> local(n_full, -1);
    std::vector<int> vertices;
    vertices.reserve(n_full);
    for (int i = 0; i < n_full; ++i) {
        if (!keep[i]) continue;
        local[i] = static_cast<int>(vertices.size());
        vertices.push_back(i);
    }
    if (vertices.empty()) {
        error = "no atoms after hydrogen suppression";
        return false;
    }

    graph.n = static_cast<int>(vertices.size());
    graph.element.resize(graph.n);
    graph.charge.resize(graph.n);
    graph.hcount.resize(graph.n);
    graph.adj.resize(graph.n);
    graph.degree.resize(graph.n);
    for (int i = 0; i < graph.n; ++i) {
        int old = vertices[i];
        graph.element[i] = std::move(symbol[old]);
        graph.charge[i] = atoms[old].charge;
        graph.hcount[i] = hcount[old];
    }
    for (int i = 0; i < graph.n; ++i) {
        int old = vertices[i];
        for (int nb : full_adj[old]) {
            int j = local[nb];
            if (j >= 0) graph.adj[i].push_back(j);
        }
        if (graph.adj[i].size() > 1) {
            std::sort(graph.adj[i].begin(), graph.adj[i].end());
            graph.adj[i].erase(std::unique(graph.adj[i].begin(), graph.adj[i].end()), graph.adj[i].end());
        }
        graph.degree[i] = static_cast<int>(graph.adj[i].size());
    }
    return true;
}

Result make_fallback(const std::string& error) {
    Result result;
    result.fallback = true;
    result.error = error;
    return result;
}

struct HGraphKey {
    std::uint64_t hash = 0;
    int n = 0;
    std::vector<std::string> element;
    std::vector<int> charge;
    std::vector<int> hcount;
    std::vector<int> adj_flat;  // -1 delimited per vertex

    bool operator==(const HGraphKey& o) const noexcept {
        return hash == o.hash && n == o.n && charge == o.charge &&
               hcount == o.hcount && adj_flat == o.adj_flat && element == o.element;
    }
};

struct HGraphKeyHash {
    std::size_t operator()(const HGraphKey& k) const noexcept {
        return static_cast<std::size_t>(k.hash);
    }
};

HGraphKey make_graph_key(const HGraph& graph) {
    const int n = graph.n;
    std::vector<int> perm(n);
    std::iota(perm.begin(), perm.end(), 0);
    std::sort(perm.begin(), perm.end(), [&](int a, int b) {
        if (graph.element[a] != graph.element[b]) return graph.element[a] < graph.element[b];
        if (graph.hcount[a] != graph.hcount[b]) return graph.hcount[a] < graph.hcount[b];
        if (graph.degree[a] != graph.degree[b]) return graph.degree[a] < graph.degree[b];
        return graph.charge[a] < graph.charge[b];
    });

    int inv[kMaxSmilesAtoms];
    for (int i = 0; i < n; ++i) inv[perm[i]] = i;

    HGraphKey key;
    key.n = n;
    key.element.resize(n);
    key.charge.resize(n);
    key.hcount.resize(n);
    key.adj_flat.reserve(static_cast<std::size_t>(n) * 4);

    std::uint64_t h = 1469598103934665603ULL;
    auto mix = [&](std::uint64_t v) {
        h ^= v;
        h *= 1099511628211ULL;
    };
    mix(static_cast<std::uint64_t>(n));

    int nb_buf[kMaxSmilesAtoms];
    for (int i = 0; i < n; ++i) {
        const int old = perm[i];
        key.element[i] = graph.element[old];
        key.charge[i] = graph.charge[old];
        key.hcount[i] = graph.hcount[old];
        for (unsigned char ch : key.element[i]) mix(ch);
        mix(0xFFULL);
        mix(static_cast<std::uint64_t>(key.charge[i] + 128));
        mix(static_cast<std::uint64_t>(key.hcount[i]));

        const auto& adj_old = graph.adj[old];
        const int d = static_cast<int>(adj_old.size());
        for (int j = 0; j < d; ++j) nb_buf[j] = inv[adj_old[j]];
        if (d > 1) std::sort(nb_buf, nb_buf + d);
        for (int j = 0; j < d; ++j) {
            key.adj_flat.push_back(nb_buf[j]);
            mix(static_cast<std::uint64_t>(nb_buf[j]));
        }
        key.adj_flat.push_back(-1);
        mix(0xFEULL);
    }
    key.hash = h;
    return key;
}

}  // namespace

Result canonical_smiles(const std::vector<Atom>& atoms,
                        const std::vector<Bond>& bonds,
                        const Options& options) {
    Result result;
    if (atoms.empty()) {
        result.error = "empty atom list";
        return result;
    }
    if (atoms.size() > options.max_atoms) {
        return make_fallback("atom count exceeds max_atoms");
    }

    HGraph graph;
    std::string error;
    if (!build_h_suppressed(atoms, bonds, graph, error)) {
        result.error = error;
        return result;
    }

    // Fast path: 1 heavy atom (H2O, NH3, CH4, OH, CH3, NH4+, etc.)
    if (graph.n == 1) {
        std::string out;
        out.reserve(8 + static_cast<std::size_t>(graph.hcount[0]) * 5);
        append_atom_token(out, graph, 0);
        for (int i = 0; i < graph.hcount[0]; ++i) out += "([H])";
        result.smiles = std::move(out);
        return result;
    }

    // Fast path: 2 connected heavy atoms (O2, N2, H2, CO, NO, C2H6, CH3OH, etc.)
    if (graph.n == 2 && graph.degree[0] == 1) {
        auto emit_pair = [&](int a, int b) {
            std::string s;
            s.reserve(16 + static_cast<std::size_t>(graph.hcount[a] + graph.hcount[b]) * 5);
            append_atom_token(s, graph, a);
            for (int i = 0; i < graph.hcount[a]; ++i) s += "([H])";
            append_atom_token(s, graph, b);
            for (int i = 0; i < graph.hcount[b]; ++i) s += "([H])";
            return s;
        };
        int cmp = 0;
        if (graph.element[0] != graph.element[1]) cmp = (graph.element[0] < graph.element[1]) ? -1 : 1;
        else if (graph.hcount[0] != graph.hcount[1]) cmp = (graph.hcount[0] < graph.hcount[1]) ? -1 : 1;

        if (cmp < 0) {
            result.smiles = emit_pair(0, 1);
        } else if (cmp > 0) {
            result.smiles = emit_pair(1, 0);
        } else {
            std::string s01 = emit_pair(0, 1);
            std::string s10 = emit_pair(1, 0);
            result.smiles = (s01 < s10) ? std::move(s01) : std::move(s10);
        }
        return result;
    }

    // Thread-local exact graph cache for 3..200 heavy-atom molecules
    const bool use_cache = (graph.n >= 3 && graph.n <= static_cast<int>(kMaxSmilesAtoms));
    thread_local std::unordered_map<HGraphKey, std::string, HGraphKeyHash> smiles_cache;
    HGraphKey cache_key;
    if (use_cache) {
        cache_key = make_graph_key(graph);
        auto it = smiles_cache.find(cache_key);
        if (it != smiles_cache.end()) {
            result.smiles = it->second;
            return result;
        }
    }

    int component_count = 0;
    std::vector<int> component = component_of(graph, component_count);

    SearchContext context;
    if (component_count == 1) {
        std::vector<int> colors = initial_colors(graph);
        bool ok = true;
        colors = refine(graph, std::move(colors), options.max_refine_rounds, ok);
        if (!ok) return make_fallback("colour refinement budget exceeded");
        std::string piece = individualise(graph, colors, options, context);
        if (!context.ok) return make_fallback(context.error);
        if (piece.empty()) return make_fallback("empty SMILES");
        if (use_cache && smiles_cache.size() < 16384) {
            smiles_cache.emplace(std::move(cache_key), piece);
        }
        result.smiles = std::move(piece);
        return result;
    }

    std::vector<std::string> pieces;
    pieces.reserve(component_count);
    for (int c = 0; c < component_count; ++c) {
        std::vector<int> vertices;
        for (int v = 0; v < graph.n; ++v) {
            if (component[v] == c) vertices.push_back(v);
        }
        HGraph part = subgraph(graph, vertices);
        std::vector<int> colors = initial_colors(part);
        bool ok = true;
        colors = refine(part, std::move(colors), options.max_refine_rounds, ok);
        if (!ok) {
            return make_fallback("colour refinement budget exceeded");
        }
        std::string piece = individualise(part, colors, options, context);
        if (!context.ok) {
            return make_fallback(context.error);
        }
        pieces.push_back(std::move(piece));
    }

    std::sort(pieces.begin(), pieces.end());
    std::string joined;
    for (std::size_t i = 0; i < pieces.size(); ++i) {
        if (i > 0) joined.push_back('.');
        joined += pieces[i];
    }
    if (joined.empty()) {
        return make_fallback("empty SMILES");
    }
    result.smiles = std::move(joined);
    return result;
}

std::uint64_t smiles_id(const std::string& smiles) {
    return fnv1a64("smiles|" + smiles);
}

std::uint64_t formula_id(const std::string& formula) {
    return fnv1a64("formula|" + formula);
}

}  // namespace reax_smiles

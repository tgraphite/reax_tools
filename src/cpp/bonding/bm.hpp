#pragma once
#include <vector>
namespace bm {
struct Edge {
    int i, j, w;
};
struct Stats {
    long long optimum = 0;
    bool saturated = false;
};
// Only edges in every optimum are included. Positive integral weights,
// nonnegative capacities, distinct endpoints and no parallel edges.
std::vector<int> solve(const std::vector<int> &b, const std::vector<Edge> &es, Stats &stats);
} // namespace bm

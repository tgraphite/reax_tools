#pragma once
#include "bm.hpp"
namespace reduced {
using V = std::vector<int>;
using Edges = std::vector<bm::Edge>;
// The only output is an include/exclude bit in input edge order.
V select(const V &capacity, const Edges &edges);
} // namespace reduced

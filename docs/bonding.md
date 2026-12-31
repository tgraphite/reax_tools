# Bond perception and regression tests

[Home](../README.md) · [中文首页](../README_zh.md) · [Release notes](../CHANGELOG.md)

## The public result

For each frame, consider positive-capacity atoms other than X. A pair is eligible if its distance d is strictly below R, the mean of the element radii multiplied by the global scale. The [candidate builder](../src/cpp/system.cpp) uses squared distances and assigns a positive integer weight to every competing candidate.

```text
w(e) = max(1, round(1,000,000 × (1 − d²/R²)))
maximize   Σ w(e) x(e)
subject to x(e) ∈ {0, 1} and Σ x(e) ≤ capacity(v) over edges incident to v
```

A coordination limit is an upper bound. A link's score measures geometric preference. It has no energy units. Compute the family of optimal assignments implicitly and keep their intersection P. For three equally spaced H atoms with only consecutive links eligible and capacity one, either link alone gives the same maximum. Reversing the chain swaps them. Taking both violates capacity. P contains neither. The projected score can therefore be strictly below the optimum.

- **Relabeling.** Permuting vertices and carrying their capacities and edge weights with them is a score-preserving bijection of feasible assignments. The optimal family and its intersection commute with this permutation. Internal choices of representative, tree or adjacency order do not affect P. A rotation or file conversion that rounds a distance across a cutoff or an integer-weight boundary can change the given graph.
- **Idempotence.** P is feasible. All weights are positive, so selecting every edge of P is the unique optimum on P. Thus P(P(E)) = P(E). Cross-frame analysis also requires persistent physical atom IDs. Output row order, molecule ranks and event numbers are separate conventions.

## How the core computes P

1. A vertex with no more candidates than capacity never couples decisions. Keep edges with two such endpoints. Group the rest by connected overloaded vertices. A single overloaded center uses a weight order statistic with strict comparison at the capacity boundary.
2. [Strict exchange bounds](../src/cpp/bonding/reduce.cpp) fix edges in rounds. To insert an absent edge, at most one other edge at each endpoint needs to be dropped. At a full endpoint with capacity b, the b-th largest alternative weight bounds that loss from above. If the gain strictly exceeds both bounds combined, every optimum includes it. Conversely, b better alternatives at one endpoint, each discounted by its other endpoint's eviction bound, rule out a strictly inferior candidate. Ties go to the next stage.
3. On a connected residual graph of m edges and n vertices, fix the r = m−n+1 non-tree choices and solve the tree by two passes for r ≤ 8. For r ≥ 3 and at most 128 edges, [biconnected blocks](../src/cpp/bonding/blocks.hpp) can reduce work if at least two blocks contain cycles and each has at most 12 edges. The [block tree](../src/cpp/bonding/block_dp.hpp) passes exact slot consumption through articulation vertices. Tied states intersect forced edges. Independent subtrees combine their disjoint edge sets. These cutoffs only select algorithms.
4. [General matching](../src/cpp/bonding/bm.cpp) represents each physical edge by two endpoint vertices, either paired internally at cost 2w or assigned to individual atom slots for free. A parity chain allows any even set of unused slots, with one dummy slot if necessary. Match consecutive unused slots along alternating sections of the chain, bypassing occupied slots. Thus every physical assignment extends to a perfect matching and the cost is twice the rejected weight.
5. An even-regular graph with a common smaller even capacity admits a saturated solution by 2-factorization. Here the solver first uses rejection slots and a [fractional initialization](../src/cpp/bonding/start.hpp) on the bipartite double cover. A [primal-dual search](../src/cpp/bonding/matching.hpp) closes the remaining odd cycles. Perfect matching coverage, odd-set dual feasibility and equality of cost and lower bound are checked in integer units. To certify saturation, let p(h) sum the dual prices of sets containing a rejection endpoint h. Leaving extra rejected endpoints unmatched can lower the dual bound by at most the sum of their p(h), yet each costs w(h) extra in the doubled objective. Require p(h) < w(h) for every endpoint. Otherwise solve the full inequality problem.
6. Only edges in an optimal representative can be common. For q candidates still being checked, multiply all integer weights by q+1 and subtract one for each target. This cannot sacrifice even one unit of the original objective. If an alternate optimum omits any targets, drop them from consideration and repeat. If none can be omitted, the rest are forced. Compare physical edges throughout, since auxiliary slots are interchangeable.

The matching algorithm follows the [primal-dual treatment of weighted matching](https://courses.grainger.illinois.edu/cs586/sp2022/main.pdf#page=125). The initializer uses [cost scaling](https://people.orie.cornell.edu/dpw/orie633/LectureNotes/lecture14.pdf). High coordination and connected competition can dominate memory and runtime. No size threshold switches to greedy selection.

## Run the checks

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 4
(cd build && ctest --output-on-failure)
```

The [matching test](../test/cpp/bonding_test.cpp) compares both the direct solver and the reduced path to exhaustive enumeration on 1,200 small graphs and tests permutations, projection, regular graphs, coupled odd cycles and symmetric ties. With Python 3.8+ available at configure time, CTest also runs the frame and triclinic tests and [replays the walkthrough](../test/test_walkthrough.py). The latter compares all eight CSVs at one and four requested workers. OVITO import checks are optional. Reconfigure in a separate build directory with `-DREAX_ENABLE_THREADS=OFF` to exercise the serial build. Set `CMAKE_RUNTIME_OUTPUT_DIRECTORY` to isolate its executables.

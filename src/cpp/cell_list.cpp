#include "cell_list.h"

#include <algorithm>
#include <cmath>
#include <vector>

Cell_list::Cell_list(const std::vector<Atom*>& atoms, float in_radius, const Cell& in_cell, int in_max_neigh)
    : cell(in_cell), radius(in_radius), radius_sq(in_radius * in_radius), max_neigh(in_max_neigh) {
    cell_nx = 1;
    cell_ny = 1;
    cell_nz = 1;
    if (radius > 0.0f) {
        if (cell.orthogonal) {
            cell_nx = std::max(1, static_cast<int>(std::floor(cell.lx / static_cast<double>(radius))));
            cell_ny = std::max(1, static_cast<int>(std::floor(cell.ly / static_cast<double>(radius))));
            cell_nz = std::max(1, static_cast<int>(std::floor(cell.lz / static_cast<double>(radius))));
        } else {
            for (int i = 0; i < 3; ++i) {
                const double reciprocal_norm = Cell::norm({cell.inv[i][0], cell.inv[i][1], cell.inv[i][2]});
                int n = 1;
                if (reciprocal_norm > 0.0) {
                    n = static_cast<int>(std::floor(1.0 / (static_cast<double>(radius) * reciprocal_norm)));
                }
                if (n < 1) n = 1;
                if (i == 0) cell_nx = n;
                if (i == 1) cell_ny = n;
                if (i == 2) cell_nz = n;
            }
        }
    }
    cell_nyz = cell_ny * cell_nz;
    const std::size_t ncells = static_cast<std::size_t>(cell_nx) * cell_ny * cell_nz;
    const std::size_t natoms = atoms.size();

    std::vector<int> atom_cell(natoms);
    std::vector<std::array<float, 3>> wrapped_coords(natoms);
    cell_head.assign(ncells + 1, 0);

    if (cell.orthogonal) {
        const double inv_lx = cell.inv_lx;
        const double inv_ly = cell.inv_ly;
        const double inv_lz = cell.inv_lz;
        const double lx = cell.lx;
        const double ly = cell.ly;
        const double lz = cell.lz;
        for (std::size_t i = 0; i < natoms; ++i) {
            const auto& r = atoms[i]->coord;
            double rx = static_cast<double>(r[0]);
            double ry = static_cast<double>(r[1]);
            double rz = static_cast<double>(r[2]);
            double fx = rx * inv_lx;
            double fy = ry * inv_ly;
            double fz = rz * inv_lz;
            if (cell.periodic[0] && (fx < 0.0 || fx >= 1.0)) { fx -= std::floor(fx); rx = fx * lx; }
            if (cell.periodic[1] && (fy < 0.0 || fy >= 1.0)) { fy -= std::floor(fy); ry = fy * ly; }
            if (cell.periodic[2] && (fz < 0.0 || fz >= 1.0)) { fz -= std::floor(fz); rz = fz * lz; }
            wrapped_coords[i] = {static_cast<float>(rx), static_cast<float>(ry), static_cast<float>(rz)};
            int ix = static_cast<int>(fx * cell_nx);
            int iy = static_cast<int>(fy * cell_ny);
            int iz = static_cast<int>(fz * cell_nz);
            if (ix < 0) ix = 0; else if (ix >= cell_nx) ix = cell_nx - 1;
            if (iy < 0) iy = 0; else if (iy >= cell_ny) iy = cell_ny - 1;
            if (iz < 0) iz = 0; else if (iz >= cell_nz) iz = cell_nz - 1;
            const int cid = ix * cell_nyz + iy * cell_nz + iz;
            atom_cell[i] = cid;
            cell_head[cid + 1]++;
        }
    } else {
        for (std::size_t i = 0; i < natoms; ++i) {
            std::array<double, 3> f = cell.fractional_arr(atoms[i]->coord);
            for (int d = 0; d < 3; ++d) {
                if (cell.periodic[d]) f[d] -= std::floor(f[d]);
            }
            const auto wc = cell.cartesian(f);
            wrapped_coords[i] = {static_cast<float>(wc[0]), static_cast<float>(wc[1]), static_cast<float>(wc[2])};
            int ix = static_cast<int>(std::floor(f[0] * cell_nx));
            int iy = static_cast<int>(std::floor(f[1] * cell_ny));
            int iz = static_cast<int>(std::floor(f[2] * cell_nz));
            if (ix < 0) ix = 0; else if (ix >= cell_nx) ix = cell_nx - 1;
            if (iy < 0) iy = 0; else if (iy >= cell_ny) iy = cell_ny - 1;
            if (iz < 0) iz = 0; else if (iz >= cell_nz) iz = cell_nz - 1;
            const int cid = ix * cell_nyz + iy * cell_nz + iz;
            atom_cell[i] = cid;
            cell_head[cid + 1]++;
        }
    }

    // Prefix sum
    for (std::size_t c = 0; c < ncells; ++c) {
        cell_head[c + 1] += cell_head[c];
    }

    // Scatter into CSR arrays
    cell_atom_ptrs.resize(natoms);
    cell_coords.resize(natoms);
    std::vector<int> cursor(cell_head.begin(), cell_head.begin() + ncells);
    for (std::size_t i = 0; i < natoms; ++i) {
        const int pos = cursor[atom_cell[i]]++;
        cell_atom_ptrs[pos] = atoms[i];
        cell_coords[pos] = wrapped_coords[i];
    }
}

void Cell_list::search_all_neighbors() {
    const std::size_t max_n = static_cast<std::size_t>(max_neigh);
    const float r2_cut = radius_sq;
    const auto* coords = cell_coords.data();
    Atom* const* ptrs = cell_atom_ptrs.data();

    if (cell_nx >= 3 && cell_ny >= 3 && cell_nz >= 3) {
        // Half-shell 13 forward neighbor offsets + self cell.
        // Because cell_coords are wrapped into [0,1)^3 and cell width >= radius,
        // each cell pair has a fixed periodic image shift (sx, sy, sz), so the
        // inner distance loop is completely branchless pure float arithmetic!
        static constexpr int kOffsets[13][3] = {
            {0, 0, 1},
            {0, 1, -1}, {0, 1, 0}, {0, 1, 1},
            {1, -1, -1}, {1, -1, 0}, {1, -1, 1},
            {1, 0, -1}, {1, 0, 0}, {1, 0, 1},
            {1, 1, -1}, {1, 1, 0}, {1, 1, 1}
        };

        const float ax = static_cast<float>(cell.a[0]), ay = static_cast<float>(cell.a[1]), az = static_cast<float>(cell.a[2]);
        const float bx = static_cast<float>(cell.b[0]), by = static_cast<float>(cell.b[1]), bz = static_cast<float>(cell.b[2]);
        const float cx = static_cast<float>(cell.c[0]), cy = static_cast<float>(cell.c[1]), cz = static_cast<float>(cell.c[2]);

        for (int ix = 0; ix < cell_nx; ++ix) {
            for (int iy = 0; iy < cell_ny; ++iy) {
                for (int iz = 0; iz < cell_nz; ++iz) {
                    const int c1 = ix * cell_nyz + iy * cell_nz + iz;
                    const int s1 = cell_head[c1];
                    const int e1 = cell_head[c1 + 1];
                    if (s1 == e1) continue;

                    // Same cell: zero periodic shift
                    for (int p = s1; p < e1; ++p) {
                        Atom* ap = ptrs[p];
                        const float px = coords[p][0];
                        const float py = coords[p][1];
                        const float pz = coords[p][2];
                        for (int q = p + 1; q < e1; ++q) {
                            const float dx = px - coords[q][0];
                            const float dy = py - coords[q][1];
                            const float dz = pz - coords[q][2];
                            const float d2 = dx * dx + dy * dy + dz * dz;
                            if (d2 < r2_cut) {
                                Atom* aq = ptrs[q];
                                if (ap->neighs.size() < max_n) ap->neighs.push_back({aq, d2});
                                if (aq->neighs.size() < max_n) aq->neighs.push_back({ap, d2});
                            }
                        }
                    }

                    // 13 forward neighbor cells
                    for (int k = 0; k < 13; ++k) {
                        int nx = ix + kOffsets[k][0];
                        int wx = 0;
                        if (nx >= cell_nx) {
                            if (!cell.periodic[0]) continue;
                            nx -= cell_nx; wx = -1;
                        }

                        int ny = iy + kOffsets[k][1];
                        int wy = 0;
                        if (ny < 0) {
                            if (!cell.periodic[1]) continue;
                            ny += cell_ny; wy = 1;
                        } else if (ny >= cell_ny) {
                            if (!cell.periodic[1]) continue;
                            ny -= cell_ny; wy = -1;
                        }

                        int nz = iz + kOffsets[k][2];
                        int wz = 0;
                        if (nz < 0) {
                            if (!cell.periodic[2]) continue;
                            nz += cell_nz; wz = 1;
                        } else if (nz >= cell_nz) {
                            if (!cell.periodic[2]) continue;
                            nz -= cell_nz; wz = -1;
                        }

                        const int c2 = nx * cell_nyz + ny * cell_nz + nz;
                        const int s2 = cell_head[c2];
                        const int e2 = cell_head[c2 + 1];
                        if (s2 == e2) continue;

                        const float sx = wx * ax + wy * bx + wz * cx;
                        const float sy = wx * ay + wy * by + wz * cy;
                        const float sz = wx * az + wy * bz + wz * cz;

                        for (int p = s1; p < e1; ++p) {
                            Atom* ap = ptrs[p];
                            const float px = coords[p][0] + sx;
                            const float py = coords[p][1] + sy;
                            const float pz = coords[p][2] + sz;
                            for (int q = s2; q < e2; ++q) {
                                const float dx = px - coords[q][0];
                                const float dy = py - coords[q][1];
                                const float dz = pz - coords[q][2];
                                const float d2 = dx * dx + dy * dy + dz * dz;
                                if (d2 < r2_cut) {
                                    Atom* aq = ptrs[q];
                                    if (ap->neighs.size() < max_n) ap->neighs.push_back({aq, d2});
                                    if (aq->neighs.size() < max_n) aq->neighs.push_back({ap, d2});
                                }
                            }
                        }
                    }
                }
            }
        }
    } else {
        // Small periodic box: deduplicate 3x3x3 stencil and use exact cell.distance_sq
        for (int ix = 0; ix < cell_nx; ++ix) {
            for (int iy = 0; iy < cell_ny; ++iy) {
                for (int iz = 0; iz < cell_nz; ++iz) {
                    const int c1 = ix * cell_nyz + iy * cell_nz + iz;
                    const int s1 = cell_head[c1];
                    const int e1 = cell_head[c1 + 1];
                    if (s1 == e1) continue;

                    int uniq[27];
                    int count = 0;
                    for (int dx = -1; dx <= 1; ++dx) {
                        int nx = ix + dx;
                        if (nx < 0 || nx >= cell_nx) {
                            if (!cell.periodic[0]) continue;
                            nx = (nx + cell_nx) % cell_nx;
                        }
                        for (int dy = -1; dy <= 1; ++dy) {
                            int ny = iy + dy;
                            if (ny < 0 || ny >= cell_ny) {
                                if (!cell.periodic[1]) continue;
                                ny = (ny + cell_ny) % cell_ny;
                            }
                            for (int dz = -1; dz <= 1; ++dz) {
                                int nz = iz + dz;
                                if (nz < 0 || nz >= cell_nz) {
                                    if (!cell.periodic[2]) continue;
                                    nz = (nz + cell_nz) % cell_nz;
                                }
                                const int c2 = nx * cell_nyz + ny * cell_nz + nz;
                                if (c2 >= c1) uniq[count++] = c2;
                            }
                        }
                    }
                    std::sort(uniq, uniq + count);
                    const int ucount = static_cast<int>(std::unique(uniq, uniq + count) - uniq);
                    for (int u = 0; u < ucount; ++u) {
                        const int c2 = uniq[u];
                        const int s2 = cell_head[c2];
                        const int e2 = cell_head[c2 + 1];
                        if (s2 == e2) continue;
                        if (c2 == c1) {
                            for (int p = s1; p < e1; ++p) {
                                Atom* ap = ptrs[p];
                                const auto rp = coords[p];
                                for (int q = p + 1; q < e1; ++q) {
                                    const float d2 = cell.distance_sq(rp, coords[q]);
                                    if (d2 < r2_cut) {
                                        Atom* aq = ptrs[q];
                                        if (ap->neighs.size() < max_n) ap->neighs.push_back({aq, d2});
                                        if (aq->neighs.size() < max_n) aq->neighs.push_back({ap, d2});
                                    }
                                }
                            }
                        } else {
                            for (int p = s1; p < e1; ++p) {
                                Atom* ap = ptrs[p];
                                const auto rp = coords[p];
                                for (int q = s2; q < e2; ++q) {
                                    const float d2 = cell.distance_sq(rp, coords[q]);
                                    if (d2 < r2_cut) {
                                        Atom* aq = ptrs[q];
                                        if (ap->neighs.size() < max_n) ap->neighs.push_back({aq, d2});
                                        if (aq->neighs.size() < max_n) aq->neighs.push_back({ap, d2});
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

#pragma once

#include <array>
#include <vector>

#include "cell.h"
#include "system.h"

class Cell_list {
public:
    Cell cell;
    float radius = 0.0f;
    float radius_sq = 0.0f;
    int cell_nx = 1, cell_ny = 1, cell_nz = 1, cell_nyz = 1;
    int max_neigh = 10;

    // Flat CSR layout: atoms in cell c live at [cell_head[c], cell_head[c+1])
    std::vector<int> cell_head;
    std::vector<Atom*> cell_atom_ptrs;
    std::vector<std::array<float, 3>> cell_coords;

    Cell_list(const std::vector<Atom*>& atoms, float radius, const Cell& in_cell, int max_neigh);
    ~Cell_list() = default;

    void search_all_neighbors();
};

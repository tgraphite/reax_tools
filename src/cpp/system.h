#pragma once

#include <array>
#include <cstdint>
#include <cstdio>
#include <deque>
#include <fstream>
#include <map>
#include <mutex>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "cell.h"
#include "fast_io.h"
#include "fmt/format.h"
#include "reax_counter.h"
#include "string_tools.h"

struct Atom;
struct Bond;
struct Molecule;
class System;

// Inline-buffered small vector for atom neighbor/bond lists (zero heap alloc for <= N items).
template <typename T, std::size_t N>
class SmallVec {
public:
    std::size_t size() const noexcept { return size_; }
    bool empty() const noexcept { return size_ == 0; }

    void clear() noexcept {
        size_ = 0;
        if (!overflow_.empty()) overflow_.clear();
    }

    void push_back(const T& v) {
        if (size_ < N) {
            inline_[size_++] = v;
        } else {
            if (overflow_.empty()) {
                overflow_.reserve(N * 2);
                overflow_.assign(inline_.begin(), inline_.end());
            }
            overflow_.push_back(v);
            ++size_;
        }
    }

    void emplace_back(T&& v) {
        if (size_ < N) {
            inline_[size_++] = std::move(v);
        } else {
            if (overflow_.empty()) {
                overflow_.reserve(N * 2);
                overflow_.assign(inline_.begin(), inline_.end());
            }
            overflow_.push_back(std::move(v));
            ++size_;
        }
    }

    T* data() noexcept { return overflow_.empty() ? inline_.data() : overflow_.data(); }
    const T* data() const noexcept { return overflow_.empty() ? inline_.data() : overflow_.data(); }

    T* begin() noexcept { return data(); }
    T* end() noexcept { return data() + size_; }
    const T* begin() const noexcept { return data(); }
    const T* end() const noexcept { return data() + size_; }

    T& operator[](std::size_t i) noexcept { return data()[i]; }
    const T& operator[](std::size_t i) const noexcept { return data()[i]; }

    bool contains(const T& v) const noexcept {
        const T* p = data();
        for (std::size_t i = 0; i < size_; ++i) {
            if (p[i] == v) return true;
        }
        return false;
    }

private:
    std::array<T, N> inline_{};
    std::vector<T> overflow_;
    std::size_t size_ = 0;
};

struct pair_hash {
    std::size_t operator()(const std::pair<unsigned int, unsigned int>& p) const noexcept {
        return std::hash<unsigned int>()(p.first) ^ (std::hash<unsigned int>()(p.second) << 1);
    }
};

struct Atom {
    int id = 0;
    int index = 0;
    int type_id = 0;
    int max_valence = 4;
    bool saturated = false;
    bool on_ring = false;
    // Smallest ring containing this atom; 0 for non-ring atoms.
    int ringsize = 0;

    Molecule* belong_molecule = nullptr;

    std::array<float, 3> coord{{0.0f, 0.0f, 0.0f}};
    std::string type_name;

    // Neighbor list stores (other_atom, distance_sq)
    SmallVec<std::pair<Atom*, float>, 12> neighs;
    SmallVec<Atom*, 8> bonded_atoms;
    SmallVec<Bond*, 8> bonds;

    Atom() = default;
    Atom(int _id, int _index, int _type_id, int _max_valence,
         const std::array<float, 3>& _coord, const std::string& _type_name)
        : id(_id),
          index(_index),
          type_id(_type_id),
          max_valence(_max_valence),
          coord(_coord),
          type_name(_type_name) {}

    inline std::string info() const {
        return fmt::format("{:6} {:3} {} {:>6.2f} {:>6.2f} {:>6.2f}\n", id, type_id, type_name, coord[0], coord[1],
            coord[2]);
    }
};

namespace std {
    template <>
    struct hash<Atom> {
        std::size_t operator()(const Atom& atom) const noexcept { return std::hash<int>()(atom.id); }
    };
}  // namespace std
inline bool operator==(const Atom& lhs, const Atom& rhs) { return lhs.id == rhs.id; }

struct Bond {
    Atom* atom_i = nullptr;
    Atom* atom_j = nullptr;
    int order = 1;

    Bond() = default;
    Bond(Atom* _atom_i, Atom* _atom_j) : atom_i(_atom_i), atom_j(_atom_j) {}

    inline std::string info() const {
        return fmt::format("{}{}-{}{}\n", atom_i->type_name, atom_i->id, atom_j->type_name, atom_j->id);
    }
};

inline bool operator==(const Bond& lhs, const Bond& rhs) {
    return (lhs.atom_i == rhs.atom_i && lhs.atom_j == rhs.atom_j) ||
        (lhs.atom_i == rhs.atom_j && lhs.atom_j == rhs.atom_i);
}

struct Molecule {
    int id = 0;
    unsigned int hash = 0;
    std::uint64_t structure_id = 0;
    std::string formula;
    std::string smiles;  // empty for formula-level fallback (>200 atoms or failed search)

    std::vector<int> atom_ids;       // sorted ascending
    std::vector<Atom*> mol_atoms;
    std::vector<Bond*> mol_bonds;
    std::map<std::string, int> types_nums;

    Molecule() = default;
    explicit Molecule(int _mol_id) : id(_mol_id) {}

    inline std::string info() {
        if (formula.empty()) update_topology();
        return fmt::format("Mol: {} Atoms:{} Bonds:{}\n", formula, mol_atoms.size(), mol_bonds.size());
    }

    void update_topology();
    void update_topology_fast(const std::vector<std::string>& type_names,
                              const std::vector<int>& type_display_order,
                              std::vector<int>& local_atom_index_scratch);
};

inline bool operator==(const Molecule& lhs, const Molecule& rhs) {
    return (lhs.structure_id == rhs.structure_id);
}

class System {
public:
    bool to_destroy = false;
    bool has_boundaries = false;

    bool is_first_frame = false;
    bool is_last_frame = false;

    int total_atoms = 0;
    int total_types = 0;
    int frame_id = 0;

    float neigh_radius = 0.0f;
    unsigned int hash = 0;

    Cell cell;

    // Contiguous/chunked storage owned by System (zero per-atom/bond/mol heap allocs)
    std::vector<Atom> atom_storage;
    std::deque<Bond> bond_storage;
    std::deque<Molecule> mol_storage;

    std::vector<Atom*> atoms;
    std::vector<Molecule*> molecules;
    std::vector<Molecule*> rings;
    std::vector<Bond*> bonds;

    std::map<std::string, int> type_stoi;
    std::map<int, std::string> type_itos;
    std::vector<std::string> type_names;    // indexed by type_id
    std::vector<int> type_max_valence;      // indexed by type_id
    std::vector<uint8_t> type_is_X;         // indexed by type_id
    std::vector<float> bond_rsq_flat;       // indexed by type_i * type_stride + type_j
    std::vector<int> bond_counts_flat;      // indexed by type_i * type_stride + type_j
    int type_stride = 0;

    std::map<std::pair<int, int>, float> bond_radius_sq;
    std::map<std::pair<int, int>, float> bond_type_counts;

    std::map<int, int> ring_counts;

    System* prev_sys = nullptr;
    bool has_prev_atom_count = false;
    std::size_t prev_atom_count = 0;

    // Per-frame counters prepared in parallel and committed sequentially
    std::vector<SpeciesCountEntry> prepared_species_counts;
    std::map<std::string, int> prepared_bond_counts;
    std::map<std::string, int> prepared_atom_bonded_num_counts;
    std::map<std::string, int> prepared_ring_counts;

    SpeciesCounter* species_counter = nullptr;

    Counter<int>* bond_counter = nullptr;
    Counter<int>* ring_counter = nullptr;
    Counter<int>* atom_bonded_num_counter = nullptr;

    System();
    ~System();
    void reset_for_reuse();
    void finish();

    void set_types();
    static void reset_type_registry();
    static int register_type(const std::string& name);
    void load_xyz(FastLineReader& reader);
    void load_lammpstrj(FastLineReader& reader);

    void search_neigh();
    void search_neigh_naive();
    void search_neigh_cell_list();

    void build_bonds_by_radius();
    void build_molecules();

    void process_this();
    void prepare_counters();
    void commit_counters();
    void process_counters();

    void set_counters(SpeciesCounter* _species_counter, Counter<int>* _bond_counter, Counter<int>* _ring_counter,
        Counter<int>* _atom_bonded_num_counter) {
        species_counter = _species_counter;
        bond_counter = _bond_counter;
        ring_counter = _ring_counter;
        atom_bonded_num_counter = _atom_bonded_num_counter;
    }

    void compute_ring_counts();

    void dump_lammps_data();
    void dump_xyz_marked(FILE* file, const std::vector<std::string>& element_columns);

    std::vector<Molecule*> molecules_by_size() const;
    std::map<const Molecule*, int> molecule_dump_ids() const;
};

#pragma once

#include <algorithm>
#include <climits>
#include <cstdint>
#include <cstdio>
#include <map>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "fmt/format.h"
#include "system.h"

// Forward declarations
struct Molecule;
class System;

struct TrackedMolecule {
    static int next_id;

    int id = 0;
    int start_frame = 0;
    int end_frame = INT_MAX;
    int last_seen_frame = 0;
    int react_stamp = 0;
    int prod_stamp = 0;
    std::vector<int> atom_ids;  // sorted ascending
    std::string formula;
    std::string smiles;          // empty for formula-level fallback
    std::uint64_t structure_id = 0;

    TrackedMolecule(int frame, const Molecule* mol);

    void reset(int frame, const Molecule* mol);
    bool is_active() const { return end_frame == INT_MAX; }
    int lifetime(int current_frame) const {
        return is_active() ? current_frame - start_frame : end_frame - start_frame;
    }
    std::string to_string() const;
};

class ReactionTracker {
private:
    static constexpr int kMaxDenseAtomId = 20000000;
    bool use_dense_atoms = true;
    std::vector<TrackedMolecule*> dense_atom_to_mol;
    std::unordered_map<int, TrackedMolecule*> sparse_atom_to_mol;

    // Reusable per-frame scratch buffers
    std::vector<Molecule*> dense_curr_atom_to_mol;
    std::unordered_map<int, Molecule*> sparse_curr_atom_to_mol;
    std::vector<int> dense_processed_stamp;
    std::vector<int> dense_queued_stamp;
    int bfs_stamp = 0;
    int mol_visit_stamp = 0;

    // Reusable scratch buffers for conservation check & linear-time event overlap
    std::vector<int> r_atoms_scratch;
    std::vector<int> p_atoms_scratch;
    std::vector<int> atom_to_prod_idx_scratch;
    std::vector<int> prod_overlap_scratch;
    std::vector<int> touched_prods_scratch;

    // O(active_molecules) memory: disappeared TrackedMolecules are recycled every frame
    std::vector<TrackedMolecule*> active_molecules;
    std::vector<TrackedMolecule*> current_mol_tracked;
    std::vector<TrackedMolecule*> free_pool;

    // Streaming output buffers for reaction_events.csv and reaction_event_pairs.csv
    FILE* events_fp = nullptr;
    FILE* pairs_fp = nullptr;
    fmt::memory_buffer events_buf;
    fmt::memory_buffer pairs_buf;
    bool streams_opened = false;
    bool streams_closed = false;

    // Incrementally aggregated transfer-flow edges (O(unique_edges) memory)
    struct TransferRecord {
        std::uint64_t source_id = 0;
        std::uint64_t target_id = 0;
        std::string source_formula;
        std::string target_formula;
        std::string source_smiles;
        std::string target_smiles;
        int count = 0;
        int atom_transfer = 0;
    };
    struct PairU64Hash {
        std::size_t operator()(const std::pair<std::uint64_t, std::uint64_t>& p) const noexcept {
            std::uint64_t h = p.first ^ (p.second + 0x9e3779b97f4a7c15ULL + (p.first << 6) + (p.first >> 2));
            return static_cast<std::size_t>(h);
        }
    };
    std::unordered_map<std::pair<std::uint64_t, std::uint64_t>, TransferRecord, PairU64Hash> transfer_records;

    int stable_time_frames = 3;
    float timestep_fs = 0.25f;
    int sampling_frequency = 10;

    int next_event_id = 0;
    std::size_t pair_count = 0;
    std::size_t total_molecules_created = 0;
    int last_processed_frame = 0;
    int transfer_edge_count = 0;

    inline TrackedMolecule* get_prev_tracked(int atom_id) const {
        if (use_dense_atoms) {
            if (atom_id >= 0 && static_cast<std::size_t>(atom_id) < dense_atom_to_mol.size()) {
                return dense_atom_to_mol[atom_id];
            }
            return nullptr;
        }
        auto it = sparse_atom_to_mol.find(atom_id);
        return (it != sparse_atom_to_mol.end()) ? it->second : nullptr;
    }

    inline Molecule* get_curr_mol(int atom_id) const {
        if (use_dense_atoms) {
            if (atom_id >= 0 && static_cast<std::size_t>(atom_id) < dense_curr_atom_to_mol.size()) {
                return dense_curr_atom_to_mol[atom_id];
            }
            return nullptr;
        }
        auto it = sparse_curr_atom_to_mol.find(atom_id);
        return (it != sparse_curr_atom_to_mol.end()) ? it->second : nullptr;
    }

    void ensure_streams_open();
    void close_streams();
    TrackedMolecule* alloc_tracked(int frame_id, const Molecule* mol);
    void recycle_tracked(TrackedMolecule* tm);
    TrackedMolecule* find_or_create_tracked(const Molecule* mol, int frame_id);
    bool check_atom_conservation(const std::vector<TrackedMolecule*>& reactants,
                                 const std::vector<TrackedMolecule*>& products);
    void emit_event_pair(int event_id, int frame_id,
                         const TrackedMolecule* reactant,
                         const TrackedMolecule* product,
                         int overlap);
    void create_reaction_event(int frame_id,
                               const std::vector<TrackedMolecule*>& reactants,
                               const std::vector<TrackedMolecule*>& products);
    void detect_reactions_from_changes(int frame_id, const std::vector<int>& changed_atoms);

public:
    ReactionTracker(int stable_frames = 3, float ts = 0.25f, int freq = 10);
    ~ReactionTracker();

    void process_frame(int frame_id, const std::vector<Molecule*>& molecules);
    void finalize(int last_frame);
    void ensure_event_pairs() {}  // no-op: pairs are streamed incrementally

    void save_raw_events(const std::string& filepath);
    void save_raw_event_pairs(const std::string& filepath);
    void save_transfer_flow(const std::string& filepath);

    int get_event_count() const { return next_event_id; }
    int get_molecule_count() const { return static_cast<int>(total_molecules_created); }
    int get_transfer_edge_count() const { return transfer_edge_count; }
};

extern bool FLAG_TRACK_REACTIONS;
extern int STABLE_TIME_FRAMES;
extern float TIMESTEP_FS;
extern int SAMPLING_FREQ;

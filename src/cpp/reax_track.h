#pragma once

#include <algorithm>
#include <climits>
#include <cstdint>
#include <deque>
#include <fstream>
#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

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

    std::vector<TrackedMolecule*> predecessors;
    std::vector<TrackedMolecule*> successors;

    bool is_stable = false;
    bool is_processed = false;

    TrackedMolecule(int frame, const Molecule* mol);

    bool is_active() const { return end_frame == INT_MAX; }
    int lifetime(int current_frame) const {
        return is_active() ? current_frame - start_frame : end_frame - start_frame;
    }
    std::string to_string() const;
};

struct ReactionEvent {
    int event_id = 0;
    int frame_id = 0;
    float time_fs = 0.0f;

    std::vector<TrackedMolecule*> reactants;
    std::vector<TrackedMolecule*> products;

    ReactionEvent(int eid, int fid, float time);

    std::string get_reactants_string() const;  // formula list
    std::string get_products_string() const;
    bool check_atom_conservation() const;
};

class ReactionTracker {
private:
    // Dense atom_id -> TrackedMolecule* table for fast O(1) lookup when atom IDs are
    // non-negative and within a reasonable bound; sparse fallback otherwise.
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

    std::deque<TrackedMolecule> all_molecules;
    std::vector<TrackedMolecule*> active_molecules;
    std::vector<TrackedMolecule*> current_mol_tracked;
    std::vector<ReactionEvent> events;

    int stable_time_frames = 3;
    float timestep_fs = 0.25f;
    int sampling_frequency = 10;

    int next_event_id = 0;
    int last_processed_frame = 0;
    int transfer_edge_count = 0;

    struct CachedEventPair {
        int event_id = 0;
        int frame_id = 0;
        const TrackedMolecule* reactant = nullptr;
        const TrackedMolecule* product = nullptr;
        int overlap = 0;
    };
    std::vector<CachedEventPair> cached_pairs;
    bool pairs_computed = false;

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

    TrackedMolecule* find_or_create_tracked(const Molecule* mol, int frame_id);
    void create_reaction_event(int frame_id,
                               const std::vector<TrackedMolecule*>& reactants,
                               const std::vector<TrackedMolecule*>& products);
    void detect_reactions_from_changes(int frame_id, const std::vector<int>& changed_atoms);

public:
    ReactionTracker(int stable_frames = 3, float ts = 0.25f, int freq = 10);
    ~ReactionTracker();

    void process_frame(int frame_id, const std::vector<Molecule*>& molecules);
    void finalize(int last_frame);
    void ensure_event_pairs();

    void save_raw_events(const std::string& filepath);
    void save_raw_event_pairs(const std::string& filepath);
    void save_transfer_flow(const std::string& filepath);

    int get_event_count() const { return static_cast<int>(events.size()); }
    int get_molecule_count() const { return static_cast<int>(all_molecules.size()); }
    int get_transfer_edge_count() const { return transfer_edge_count; }
    void brief_report() const;
};

extern bool FLAG_TRACK_REACTIONS;
extern int STABLE_TIME_FRAMES;
extern float TIMESTEP_FS;
extern int SAMPLING_FREQ;

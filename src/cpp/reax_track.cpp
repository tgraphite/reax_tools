#include "reax_track.h"

#include <climits>
#include <cstdio>
#include <string>
#include <vector>

#include "argparser.h"
#include "fmt/format.h"
#include "string_tools.h"

extern bool FLAG_TRACK_REACTIONS;
extern int STABLE_TIME_FRAMES;
extern float TIMESTEP_FS;
extern int SAMPLING_FREQ;

namespace {

inline int sorted_overlap(const std::vector<int>& a, const std::vector<int>& b) {
    int overlap = 0;
    std::size_t i = 0, j = 0;
    const std::size_t na = a.size(), nb = b.size();
    while (i < na && j < nb) {
        if (a[i] == b[j]) {
            ++overlap;
            ++i;
            ++j;
        } else if (a[i] < b[j]) {
            ++i;
        } else {
            ++j;
        }
    }
    return overlap;
}

inline void flush_buf(FILE* fp, fmt::memory_buffer& buf) {
    if (fp != nullptr && buf.size() > 0) {
        std::fwrite(buf.data(), 1, buf.size(), fp);
        buf.clear();
    }
}

void append_ids(fmt::memory_buffer& out, const std::vector<TrackedMolecule*>& molecules) {
    for (std::size_t i = 0; i < molecules.size(); ++i) {
        if (i > 0) out.push_back(';');
        fmt::format_to(std::back_inserter(out), "{}", molecules[i]->structure_id);
    }
}

std::string join_formulas(const std::vector<TrackedMolecule*>& molecules) {
    std::string out;
    for (std::size_t i = 0; i < molecules.size(); ++i) {
        if (i > 0) out += ";";
        out += molecules[i]->formula;
    }
    return out;
}

std::string join_smiles(const std::vector<TrackedMolecule*>& molecules) {
    std::string out;
    for (std::size_t i = 0; i < molecules.size(); ++i) {
        if (i > 0) out += ";";
        out += molecules[i]->smiles;
    }
    return out;
}

}  // namespace

int TrackedMolecule::next_id = 0;

TrackedMolecule::TrackedMolecule(int frame, const Molecule* mol)
    : id(next_id++),
      start_frame(frame),
      end_frame(INT_MAX),
      atom_ids(mol->atom_ids),
      formula(mol->formula),
      smiles(mol->smiles),
      structure_id(mol->structure_id) {}

void TrackedMolecule::reset(int frame, const Molecule* mol) {
    id = next_id++;
    start_frame = frame;
    end_frame = INT_MAX;
    last_seen_frame = 0;
    react_stamp = 0;
    prod_stamp = 0;
    atom_ids = mol->atom_ids;
    formula = mol->formula;
    smiles = mol->smiles;
    structure_id = mol->structure_id;
}

std::string TrackedMolecule::to_string() const {
    return fmt::format("{}(id={},frames={}-{})", formula, id, start_frame,
                       is_active() ? "inf" : std::to_string(end_frame));
}

ReactionTracker::ReactionTracker(int stable_frames, float ts, int freq)
    : stable_time_frames(stable_frames),
      timestep_fs(ts),
      sampling_frequency(freq),
      next_event_id(0),
      last_processed_frame(0) {
    events_buf.reserve(65536);
    pairs_buf.reserve(65536);
    transfer_records.reserve(4096);
}

ReactionTracker::~ReactionTracker() {
    close_streams();
    for (auto* tm : active_molecules) delete tm;
    active_molecules.clear();
    for (auto* tm : free_pool) delete tm;
    free_pool.clear();
}

void ReactionTracker::ensure_streams_open() {
    if (streams_opened) return;
    streams_opened = true;
    events_fp = create_file("reaction_events.csv");
    if (events_fp != nullptr) {
        fmt::format_to(std::back_inserter(events_buf),
                       "event_id,frame,n_reactants,n_products,reactant_ids,product_ids,"
                       "reactant_formulas,product_formulas,reactant_smiles,product_smiles\n");
    }
    pairs_fp = create_file("reaction_event_pairs.csv");
    if (pairs_fp != nullptr) {
        fmt::format_to(std::back_inserter(pairs_buf),
                       "event_id,frame,source_id,target_id,source_formula,target_formula,"
                       "source_smiles,target_smiles,tracked_source_id,tracked_target_id,atom_overlap\n");
    }
}

void ReactionTracker::close_streams() {
    if (streams_closed) return;
    streams_closed = true;
    if (events_fp != nullptr) {
        flush_buf(events_fp, events_buf);
        fclose(events_fp);
        events_fp = nullptr;
    }
    if (pairs_fp != nullptr) {
        flush_buf(pairs_fp, pairs_buf);
        fclose(pairs_fp);
        pairs_fp = nullptr;
    }
}

TrackedMolecule* ReactionTracker::alloc_tracked(int frame_id, const Molecule* mol) {
    ++total_molecules_created;
    if (!free_pool.empty()) {
        TrackedMolecule* tm = free_pool.back();
        free_pool.pop_back();
        tm->reset(frame_id, mol);
        return tm;
    }
    return new TrackedMolecule(frame_id, mol);
}

void ReactionTracker::recycle_tracked(TrackedMolecule* tm) {
    if (tm == nullptr) return;
    if (free_pool.size() < 65536) {
        free_pool.push_back(tm);
    } else {
        delete tm;
    }
}

TrackedMolecule* ReactionTracker::find_or_create_tracked(const Molecule* mol, int frame_id) {
    if (mol->id >= 1 && static_cast<std::size_t>(mol->id) <= current_mol_tracked.size()) {
        TrackedMolecule* cached = current_mol_tracked[mol->id - 1];
        if (cached != nullptr) return cached;
    }

    if (!mol->atom_ids.empty()) {
        TrackedMolecule* prev = get_prev_tracked(mol->atom_ids[0]);
        if (prev != nullptr &&
            prev->structure_id == mol->structure_id &&
            prev->atom_ids == mol->atom_ids) {
            if (mol->id >= 1 && static_cast<std::size_t>(mol->id) <= current_mol_tracked.size()) {
                current_mol_tracked[mol->id - 1] = prev;
            }
            return prev;
        }
    }

    TrackedMolecule* tracked = alloc_tracked(frame_id, mol);
    if (mol->id >= 1 && static_cast<std::size_t>(mol->id) <= current_mol_tracked.size()) {
        current_mol_tracked[mol->id - 1] = tracked;
    }
    return tracked;
}

bool ReactionTracker::check_atom_conservation(const std::vector<TrackedMolecule*>& reactants,
                                              const std::vector<TrackedMolecule*>& products) {
    std::size_t n_r = 0, n_p = 0;
    for (const auto* mol : reactants) n_r += mol->atom_ids.size();
    for (const auto* mol : products) n_p += mol->atom_ids.size();
    if (n_r != n_p) return false;

    r_atoms_scratch.clear();
    p_atoms_scratch.clear();
    r_atoms_scratch.reserve(n_r);
    p_atoms_scratch.reserve(n_p);
    for (const auto* mol : reactants) {
        r_atoms_scratch.insert(r_atoms_scratch.end(), mol->atom_ids.begin(), mol->atom_ids.end());
    }
    for (const auto* mol : products) {
        p_atoms_scratch.insert(p_atoms_scratch.end(), mol->atom_ids.begin(), mol->atom_ids.end());
    }
    std::sort(r_atoms_scratch.begin(), r_atoms_scratch.end());
    std::sort(p_atoms_scratch.begin(), p_atoms_scratch.end());
    return r_atoms_scratch == p_atoms_scratch;
}

void ReactionTracker::emit_event_pair(int event_id, int frame_id,
                                      const TrackedMolecule* reactant,
                                      const TrackedMolecule* product,
                                      int overlap) {
    if (pairs_fp != nullptr) {
        fmt::format_to(std::back_inserter(pairs_buf), "{},{},{},{},{},{},{},{},{},{},{}\n",
                       event_id,
                       frame_id,
                       reactant->structure_id,
                       product->structure_id,
                       csv_escape(reactant->formula),
                       csv_escape(product->formula),
                       csv_escape(reactant->smiles),
                       csv_escape(product->smiles),
                       reactant->id,
                       product->id,
                       overlap);
        if (pairs_buf.size() >= 65536) flush_buf(pairs_fp, pairs_buf);
    }
    ++pair_count;

    auto key = std::make_pair(reactant->structure_id, product->structure_id);
    auto& record = transfer_records[key];
    if (record.count == 0) {
        record.source_id = reactant->structure_id;
        record.target_id = product->structure_id;
        record.source_formula = reactant->formula;
        record.target_formula = product->formula;
        record.source_smiles = reactant->smiles;
        record.target_smiles = product->smiles;
    }
    record.count += 1;
    record.atom_transfer += overlap;
}

void ReactionTracker::create_reaction_event(
    int frame_id,
    const std::vector<TrackedMolecule*>& reactants,
    const std::vector<TrackedMolecule*>& products) {
    ensure_streams_open();
    const int event_id = next_event_id++;
    if (!check_atom_conservation(reactants, products)) {
        fmt::print("Warning: Reaction event {} does not conserve atoms!\n", event_id);
    }

    if (events_fp != nullptr) {
        fmt::format_to(std::back_inserter(events_buf), "{},{},{},{},",
                       event_id, frame_id, reactants.size(), products.size());
        append_ids(events_buf, reactants);
        events_buf.push_back(',');
        append_ids(events_buf, products);
        fmt::format_to(std::back_inserter(events_buf), ",{},{},{},{}\n",
                       csv_escape(join_formulas(reactants)),
                       csv_escape(join_formulas(products)),
                       csv_escape(join_smiles(reactants)),
                       csv_escape(join_smiles(products)));
        if (events_buf.size() >= 65536) flush_buf(events_fp, events_buf);
    }

    const std::size_t nr = reactants.size();
    const std::size_t np = products.size();
    if (nr * np <= 16 || !use_dense_atoms) {
        for (const auto* reactant : reactants) {
            for (const auto* product : products) {
                const int overlap = sorted_overlap(reactant->atom_ids, product->atom_ids);
                if (overlap > 0) {
                    emit_event_pair(event_id, frame_id, reactant, product, overlap);
                }
            }
        }
    } else {
        int max_id = 0;
        for (const auto* p : products) {
            if (!p->atom_ids.empty() && p->atom_ids.back() > max_id) max_id = p->atom_ids.back();
        }
        if (static_cast<std::size_t>(max_id + 1) > atom_to_prod_idx_scratch.size()) {
            atom_to_prod_idx_scratch.resize(static_cast<std::size_t>(max_id) + 1, -1);
        }
        for (std::size_t pi = 0; pi < np; ++pi) {
            for (int aid : products[pi]->atom_ids) {
                atom_to_prod_idx_scratch[aid] = static_cast<int>(pi);
            }
        }

        if (prod_overlap_scratch.size() < np) prod_overlap_scratch.assign(np, 0);
        for (const auto* reactant : reactants) {
            touched_prods_scratch.clear();
            for (int aid : reactant->atom_ids) {
                if (aid >= 0 && aid <= max_id) {
                    const int pi = atom_to_prod_idx_scratch[aid];
                    if (pi >= 0) {
                        if (prod_overlap_scratch[pi] == 0) touched_prods_scratch.push_back(pi);
                        prod_overlap_scratch[pi]++;
                    }
                }
            }
            if (touched_prods_scratch.size() > 1) {
                std::sort(touched_prods_scratch.begin(), touched_prods_scratch.end());
            }
            for (int pi : touched_prods_scratch) {
                emit_event_pair(event_id, frame_id, reactant, products[pi], prod_overlap_scratch[pi]);
                prod_overlap_scratch[pi] = 0;
            }
        }

        for (std::size_t pi = 0; pi < np; ++pi) {
            for (int aid : products[pi]->atom_ids) {
                atom_to_prod_idx_scratch[aid] = -1;
            }
        }
    }
}

void ReactionTracker::detect_reactions_from_changes(int frame_id, const std::vector<int>& changed_atoms) {
    ++bfs_stamp;
    std::unordered_set<int> sparse_processed;
    std::vector<int> queue;
    queue.reserve(64);

    auto is_processed = [&](int atom_id) -> bool {
        if (use_dense_atoms) {
            return dense_processed_stamp[atom_id] == bfs_stamp;
        }
        return sparse_processed.count(atom_id) != 0;
    };
    auto mark_processed = [&](int atom_id) {
        if (use_dense_atoms) {
            dense_processed_stamp[atom_id] = bfs_stamp;
        } else {
            sparse_processed.insert(atom_id);
        }
    };
    auto try_enqueue = [&](int atom_id) {
        if (use_dense_atoms) {
            if (dense_processed_stamp[atom_id] != bfs_stamp && dense_queued_stamp[atom_id] != bfs_stamp) {
                dense_queued_stamp[atom_id] = bfs_stamp;
                queue.push_back(atom_id);
            }
        } else {
            if (!sparse_processed.count(atom_id)) {
                queue.push_back(atom_id);
            }
        }
    };

    for (int start_atom : changed_atoms) {
        if (is_processed(start_atom)) continue;

        ++mol_visit_stamp;
        queue.clear();
        try_enqueue(start_atom);

        std::vector<TrackedMolecule*> reactants;
        std::vector<TrackedMolecule*> products;

        std::size_t qhead = 0;
        while (qhead < queue.size()) {
            int atom_id = queue[qhead++];
            if (is_processed(atom_id)) continue;
            mark_processed(atom_id);

            TrackedMolecule* old_tracked = get_prev_tracked(atom_id);
            if (old_tracked != nullptr && old_tracked->react_stamp != mol_visit_stamp) {
                old_tracked->react_stamp = mol_visit_stamp;
                reactants.push_back(old_tracked);
                for (int a : old_tracked->atom_ids) try_enqueue(a);
            }

            Molecule* new_mol = get_curr_mol(atom_id);
            if (new_mol != nullptr) {
                TrackedMolecule* new_tracked = find_or_create_tracked(new_mol, frame_id);
                if (new_tracked->prod_stamp != mol_visit_stamp) {
                    new_tracked->prod_stamp = mol_visit_stamp;
                    products.push_back(new_tracked);
                    for (int a : new_tracked->atom_ids) try_enqueue(a);
                }
            }
        }

        if (!reactants.empty() && !products.empty()) {
            for (auto* r : reactants) {
                if (r->is_active()) r->end_frame = frame_id;
            }
            create_reaction_event(frame_id, reactants, products);
        }
    }
}

void ReactionTracker::process_frame(int frame_id, const std::vector<Molecule*>& molecules) {
    if (!FLAG_TRACK_REACTIONS) return;

    int max_atom_id = 0;
    if (use_dense_atoms) {
        for (const Molecule* mol : molecules) {
            if (!mol->atom_ids.empty()) {
                if (mol->atom_ids.front() < 0 || mol->atom_ids.back() > kMaxDenseAtomId) {
                    use_dense_atoms = false;
                    sparse_atom_to_mol.clear();
                    for (std::size_t i = 0; i < dense_atom_to_mol.size(); ++i) {
                        if (dense_atom_to_mol[i] != nullptr) {
                            sparse_atom_to_mol[static_cast<int>(i)] = dense_atom_to_mol[i];
                        }
                    }
                    dense_atom_to_mol.clear();
                    dense_curr_atom_to_mol.clear();
                    dense_processed_stamp.clear();
                    dense_queued_stamp.clear();
                    break;
                }
                if (mol->atom_ids.back() > max_atom_id) max_atom_id = mol->atom_ids.back();
            }
        }
    }

    current_mol_tracked.assign(molecules.size(), nullptr);

    if (use_dense_atoms) {
        const std::size_t needed = static_cast<std::size_t>(max_atom_id) + 1;
        if (dense_atom_to_mol.size() < needed) dense_atom_to_mol.resize(needed, nullptr);
        if (dense_curr_atom_to_mol.size() < needed) dense_curr_atom_to_mol.resize(needed, nullptr);
        if (dense_processed_stamp.size() < needed) dense_processed_stamp.resize(needed, 0);
        if (dense_queued_stamp.size() < needed) dense_queued_stamp.resize(needed, 0);

        for (Molecule* mol : molecules) {
            for (int atom_id : mol->atom_ids) dense_curr_atom_to_mol[atom_id] = mol;
        }
    } else {
        sparse_curr_atom_to_mol.clear();
        for (Molecule* mol : molecules) {
            for (int atom_id : mol->atom_ids) sparse_curr_atom_to_mol[atom_id] = mol;
        }
    }

    if (frame_id == 1 || active_molecules.empty()) {
        active_molecules.clear();
        active_molecules.reserve(molecules.size());
        for (Molecule* mol : molecules) {
            TrackedMolecule* tracked = find_or_create_tracked(mol, frame_id);
            tracked->last_seen_frame = frame_id;
            active_molecules.push_back(tracked);
            if (use_dense_atoms) {
                for (int atom_id : mol->atom_ids) dense_atom_to_mol[atom_id] = tracked;
            } else {
                for (int atom_id : mol->atom_ids) sparse_atom_to_mol[atom_id] = tracked;
            }
        }
        if (use_dense_atoms) {
            for (const Molecule* mol : molecules) {
                for (int atom_id : mol->atom_ids) dense_curr_atom_to_mol[atom_id] = nullptr;
            }
        }
        last_processed_frame = frame_id;
        return;
    }

    std::vector<int> changed_atoms;
    for (const Molecule* mol : molecules) {
        const std::uint64_t new_sid = mol->structure_id;
        for (int atom_id : mol->atom_ids) {
            TrackedMolecule* old_tracked = get_prev_tracked(atom_id);
            if (old_tracked == nullptr || old_tracked->structure_id != new_sid) {
                changed_atoms.push_back(atom_id);
            }
        }
    }

    if (!changed_atoms.empty()) {
        detect_reactions_from_changes(frame_id, changed_atoms);
    }

    std::vector<TrackedMolecule*> next_active;
    next_active.reserve(molecules.size());
    for (Molecule* mol : molecules) {
        TrackedMolecule* tracked = find_or_create_tracked(mol, frame_id);
        if (tracked->last_seen_frame != frame_id) {
            tracked->last_seen_frame = frame_id;
            next_active.push_back(tracked);
        }
    }

    // Recycle disappeared active molecules immediately (O(N) constant memory across frames!)
    for (auto* tracked : active_molecules) {
        if (tracked->last_seen_frame != frame_id) {
            if (use_dense_atoms) {
                for (int atom_id : tracked->atom_ids) dense_atom_to_mol[atom_id] = nullptr;
            }
            recycle_tracked(tracked);
        }
    }

    if (use_dense_atoms) {
        for (Molecule* mol : molecules) {
            TrackedMolecule* tracked = current_mol_tracked[mol->id - 1];
            for (int atom_id : mol->atom_ids) {
                dense_atom_to_mol[atom_id] = tracked;
                dense_curr_atom_to_mol[atom_id] = nullptr;
            }
        }
    } else {
        sparse_atom_to_mol.clear();
        for (Molecule* mol : molecules) {
            TrackedMolecule* tracked = current_mol_tracked[mol->id - 1];
            for (int atom_id : mol->atom_ids) sparse_atom_to_mol[atom_id] = tracked;
        }
    }

    active_molecules = std::move(next_active);
    last_processed_frame = frame_id;
}

void ReactionTracker::finalize(int last_frame) {
    if (!FLAG_TRACK_REACTIONS) return;
    ensure_streams_open();
    close_streams();
    for (auto* mol : active_molecules) {
        if (mol->is_active()) mol->end_frame = last_frame;
    }
}

void ReactionTracker::save_raw_events(const std::string& filepath) {
    ensure_streams_open();
    close_streams();
    fmt::print("Saved {} raw reaction events to {}\n", next_event_id, filepath);
}

void ReactionTracker::save_raw_event_pairs(const std::string& filepath) {
    ensure_streams_open();
    close_streams();
    fmt::print("Saved {} raw reaction event atom-overlap pairs to {}\n", pair_count, filepath);
}

void ReactionTracker::save_transfer_flow(const std::string& filepath) {
    std::vector<const TransferRecord*> sorted;
    sorted.reserve(transfer_records.size());
    for (const auto& [key, record] : transfer_records) sorted.push_back(&record);
    std::sort(sorted.begin(), sorted.end(), [](const TransferRecord* a, const TransferRecord* b) {
        if (a->source_id != b->source_id) return a->source_id < b->source_id;
        return a->target_id < b->target_id;
    });

    FILE* fp = create_file(filepath);
    if (fp == nullptr) return;
    fmt::memory_buffer buf;
    buf.reserve(65536);
    fmt::format_to(std::back_inserter(buf),
                   "source_id,target_id,source_formula,target_formula,source_smiles,"
                   "target_smiles,count,atom_transfer,self_loop\n");
    for (const auto* record : sorted) {
        fmt::format_to(std::back_inserter(buf), "{},{},{},{},{},{},{},{},{}\n",
                       record->source_id,
                       record->target_id,
                       csv_escape(record->source_formula),
                       csv_escape(record->target_formula),
                       csv_escape(record->source_smiles),
                       csv_escape(record->target_smiles),
                       record->count,
                       record->atom_transfer,
                       record->source_id == record->target_id ? 1 : 0);
        if (buf.size() >= 65536) flush_buf(fp, buf);
    }
    flush_buf(fp, buf);
    fclose(fp);
    transfer_edge_count = static_cast<int>(sorted.size());
    fmt::print("Saved {} raw transfer-flow edges to {}\n", sorted.size(), filepath);
}

#include "reax_track.h"

#include <climits>
#include <cstdio>
#include <map>
#include <string>
#include <unordered_map>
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
    if (buf.size() > 0) {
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

struct PairU64Hash {
    std::size_t operator()(const std::pair<std::uint64_t, std::uint64_t>& p) const noexcept {
        std::uint64_t h = p.first ^ (p.second + 0x9e3779b97f4a7c15ULL + (p.first << 6) + (p.first >> 2));
        return static_cast<std::size_t>(h);
    }
};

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

std::string TrackedMolecule::to_string() const {
    return fmt::format("{}(id={},frames={}-{})", formula, id, start_frame,
                       is_active() ? "inf" : std::to_string(end_frame));
}

ReactionEvent::ReactionEvent(int eid, int fid, float time)
    : event_id(eid), frame_id(fid), time_fs(time) {}

std::string ReactionEvent::get_reactants_string() const {
    std::string result;
    for (std::size_t i = 0; i < reactants.size(); ++i) {
        if (i > 0) result += "+";
        result += reactants[i]->formula;
    }
    return result;
}

std::string ReactionEvent::get_products_string() const {
    std::string result;
    for (std::size_t i = 0; i < products.size(); ++i) {
        if (i > 0) result += "+";
        result += products[i]->formula;
    }
    return result;
}

bool ReactionEvent::check_atom_conservation() const {
    std::size_t n_r = 0, n_p = 0;
    for (const auto* mol : reactants) n_r += mol->atom_ids.size();
    for (const auto* mol : products) n_p += mol->atom_ids.size();
    if (n_r != n_p) return false;

    std::vector<int> r_atoms;
    std::vector<int> p_atoms;
    r_atoms.reserve(n_r);
    p_atoms.reserve(n_p);
    for (const auto* mol : reactants) {
        r_atoms.insert(r_atoms.end(), mol->atom_ids.begin(), mol->atom_ids.end());
    }
    for (const auto* mol : products) {
        p_atoms.insert(p_atoms.end(), mol->atom_ids.begin(), mol->atom_ids.end());
    }
    std::sort(r_atoms.begin(), r_atoms.end());
    std::sort(p_atoms.begin(), p_atoms.end());
    return r_atoms == p_atoms;
}

ReactionTracker::ReactionTracker(int stable_frames, float ts, int freq)
    : stable_time_frames(stable_frames),
      timestep_fs(ts),
      sampling_frequency(freq),
      next_event_id(0),
      last_processed_frame(0) {}

ReactionTracker::~ReactionTracker() {
    all_molecules.clear();
}

TrackedMolecule* ReactionTracker::find_or_create_tracked(const Molecule* mol, int frame_id) {
    // 1. Already resolved for this frame?
    if (mol->id >= 1 && static_cast<std::size_t>(mol->id) <= current_mol_tracked.size()) {
        TrackedMolecule* cached = current_mol_tracked[mol->id - 1];
        if (cached != nullptr) return cached;
    }

    // 2. O(1) lookup against previous frame's active molecules via the first atom_id.
    //    Active molecules from the previous frame partition all atoms, so any active
    //    molecule with the same atom_ids MUST be the one owning atom_ids[0].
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

    // 3. Create new TrackedMolecule
    all_molecules.emplace_back(frame_id, mol);
    TrackedMolecule* tracked = &all_molecules.back();
    if (mol->id >= 1 && static_cast<std::size_t>(mol->id) <= current_mol_tracked.size()) {
        current_mol_tracked[mol->id - 1] = tracked;
    }
    return tracked;
}

void ReactionTracker::create_reaction_event(
    int frame_id,
    const std::vector<TrackedMolecule*>& reactants,
    const std::vector<TrackedMolecule*>& products) {
    float time = frame_id * timestep_fs * sampling_frequency;
    ReactionEvent event(next_event_id++, frame_id, time);
    event.reactants = reactants;
    event.products = products;
    if (!event.check_atom_conservation()) {
        fmt::print("Warning: Reaction event {} does not conserve atoms!\n", event.event_id);
    }
    events.push_back(std::move(event));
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
                for (auto* p : products) {
                    r->successors.push_back(p);
                    p->predecessors.push_back(r);
                }
            }
            for (auto* r : reactants) {
                if (r->is_active()) r->end_frame = frame_id;
            }
            create_reaction_event(frame_id, reactants, products);
        }
    }
}

void ReactionTracker::process_frame(int frame_id, const std::vector<Molecule*>& molecules) {
    if (!FLAG_TRACK_REACTIONS) return;

    // Check atom_id range for dense indexing
    int max_atom_id = 0;
    if (use_dense_atoms) {
        for (const Molecule* mol : molecules) {
            if (!mol->atom_ids.empty()) {
                if (mol->atom_ids.front() < 0 || mol->atom_ids.back() > kMaxDenseAtomId) {
                    use_dense_atoms = false;
                    // Migrate existing dense_atom_to_mol to sparse_atom_to_mol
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
        // Clear current atom_to_mol entries written this frame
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

    // Resolve all current molecules (O(1) each) BEFORE overwriting atom_to_molecule
    std::vector<TrackedMolecule*> next_active;
    next_active.reserve(molecules.size());
    for (Molecule* mol : molecules) {
        TrackedMolecule* tracked = find_or_create_tracked(mol, frame_id);
        if (tracked->last_seen_frame != frame_id) {
            tracked->last_seen_frame = frame_id;
            next_active.push_back(tracked);
        }
    }

    // Mark disappeared active molecules as ended, and clear their old atom_to_molecule slots
    for (auto* tracked : active_molecules) {
        if (tracked->last_seen_frame != frame_id) {
            if (tracked->is_active()) tracked->end_frame = frame_id;
            if (use_dense_atoms) {
                for (int atom_id : tracked->atom_ids) dense_atom_to_mol[atom_id] = nullptr;
            }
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
    for (auto* mol : active_molecules) {
        if (mol->is_active()) mol->end_frame = last_frame;
    }
}

void ReactionTracker::save_raw_events(const std::string& filepath) {
    FILE* fp = create_file(filepath);
    if (fp == nullptr) return;

    fmt::memory_buffer buf;
    buf.reserve(65536);
    fmt::format_to(std::back_inserter(buf),
                   "event_id,frame,n_reactants,n_products,reactant_ids,product_ids,"
                   "reactant_formulas,product_formulas,reactant_smiles,product_smiles\n");

    for (const auto& event : events) {
        fmt::format_to(std::back_inserter(buf), "{},{},{},{},",
                       event.event_id, event.frame_id,
                       event.reactants.size(), event.products.size());
        append_ids(buf, event.reactants);
        buf.push_back(',');
        append_ids(buf, event.products);
        fmt::format_to(std::back_inserter(buf), ",{},{},{},{}\n",
                       csv_escape(join_formulas(event.reactants)),
                       csv_escape(join_formulas(event.products)),
                       csv_escape(join_smiles(event.reactants)),
                       csv_escape(join_smiles(event.products)));
        if (buf.size() >= 65536) flush_buf(fp, buf);
    }
    flush_buf(fp, buf);
    fclose(fp);
    fmt::print("Saved {} raw reaction events to {}\n", events.size(), filepath);
}

void ReactionTracker::ensure_event_pairs() {
    if (pairs_computed) return;
    pairs_computed = true;
    cached_pairs.clear();
    cached_pairs.reserve(events.size() * 3);

    // Reusable buffers for linear-time overlap on large multi-molecule events
    std::vector<int> atom_to_prod_idx;
    std::vector<int> prod_overlap;
    std::vector<int> touched_prods;

    for (const auto& event : events) {
        const std::size_t nr = event.reactants.size();
        const std::size_t np = event.products.size();
        if (nr == 0 || np == 0) continue;

        if (nr * np <= 16 || !use_dense_atoms) {
            for (const auto* reactant : event.reactants) {
                for (const auto* product : event.products) {
                    const int overlap = sorted_overlap(reactant->atom_ids, product->atom_ids);
                    if (overlap > 0) {
                        cached_pairs.push_back({event.event_id, event.frame_id, reactant, product, overlap});
                    }
                }
            }
        } else {
            // O(sum |R| + sum |P|) linear-time overlap via dense atom->product_idx table
            int max_id = 0;
            for (const auto* p : event.products) {
                if (!p->atom_ids.empty() && p->atom_ids.back() > max_id) max_id = p->atom_ids.back();
            }
            if (static_cast<std::size_t>(max_id + 1) > atom_to_prod_idx.size()) {
                atom_to_prod_idx.resize(static_cast<std::size_t>(max_id) + 1, -1);
            }
            for (std::size_t pi = 0; pi < np; ++pi) {
                for (int aid : event.products[pi]->atom_ids) {
                    atom_to_prod_idx[aid] = static_cast<int>(pi);
                }
            }

            if (prod_overlap.size() < np) prod_overlap.assign(np, 0);
            for (const auto* reactant : event.reactants) {
                touched_prods.clear();
                for (int aid : reactant->atom_ids) {
                    if (aid >= 0 && aid <= max_id) {
                        const int pi = atom_to_prod_idx[aid];
                        if (pi >= 0) {
                            if (prod_overlap[pi] == 0) touched_prods.push_back(pi);
                            prod_overlap[pi]++;
                        }
                    }
                }
                if (touched_prods.size() > 1) {
                    std::sort(touched_prods.begin(), touched_prods.end());
                }
                for (int pi : touched_prods) {
                    cached_pairs.push_back({event.event_id, event.frame_id, reactant, event.products[pi], prod_overlap[pi]});
                    prod_overlap[pi] = 0;
                }
            }

            for (std::size_t pi = 0; pi < np; ++pi) {
                for (int aid : event.products[pi]->atom_ids) {
                    atom_to_prod_idx[aid] = -1;
                }
            }
        }
    }
}

void ReactionTracker::save_raw_event_pairs(const std::string& filepath) {
    ensure_event_pairs();
    FILE* fp = create_file(filepath);
    if (fp == nullptr) return;

    fmt::memory_buffer buf;
    buf.reserve(65536);
    fmt::format_to(std::back_inserter(buf),
                   "event_id,frame,source_id,target_id,source_formula,target_formula,"
                   "source_smiles,target_smiles,tracked_source_id,tracked_target_id,atom_overlap\n");

    for (const auto& pair : cached_pairs) {
        fmt::format_to(std::back_inserter(buf), "{},{},{},{},{},{},{},{},{},{},{}\n",
                       pair.event_id,
                       pair.frame_id,
                       pair.reactant->structure_id,
                       pair.product->structure_id,
                       csv_escape(pair.reactant->formula),
                       csv_escape(pair.product->formula),
                       csv_escape(pair.reactant->smiles),
                       csv_escape(pair.product->smiles),
                       pair.reactant->id,
                       pair.product->id,
                       pair.overlap);
        if (buf.size() >= 65536) flush_buf(fp, buf);
    }
    flush_buf(fp, buf);
    fclose(fp);
    fmt::print("Saved {} raw reaction event atom-overlap pairs to {}\n", cached_pairs.size(), filepath);
}

void ReactionTracker::save_transfer_flow(const std::string& filepath) {
    ensure_event_pairs();
    struct TransferRecord {
        std::uint64_t source_id = 0;
        std::uint64_t target_id = 0;
        const std::string* source_formula = nullptr;
        const std::string* target_formula = nullptr;
        const std::string* source_smiles = nullptr;
        const std::string* target_smiles = nullptr;
        int count = 0;
        int atom_transfer = 0;
    };

    std::unordered_map<std::pair<std::uint64_t, std::uint64_t>, TransferRecord, PairU64Hash> records;
    records.reserve(4096);
    for (const auto& pair : cached_pairs) {
        auto key = std::make_pair(pair.reactant->structure_id, pair.product->structure_id);
        auto& record = records[key];
        if (record.count == 0) {
            record.source_id = pair.reactant->structure_id;
            record.target_id = pair.product->structure_id;
            record.source_formula = &pair.reactant->formula;
            record.target_formula = &pair.product->formula;
            record.source_smiles = &pair.reactant->smiles;
            record.target_smiles = &pair.product->smiles;
        }
        record.count += 1;
        record.atom_transfer += pair.overlap;
    }

    std::vector<TransferRecord> sorted;
    sorted.reserve(records.size());
    for (const auto& [key, record] : records) sorted.push_back(record);
    std::sort(sorted.begin(), sorted.end(), [](const auto& a, const auto& b) {
        if (a.source_id != b.source_id) return a.source_id < b.source_id;
        return a.target_id < b.target_id;
    });

    FILE* fp = create_file(filepath);
    if (fp == nullptr) return;
    fmt::memory_buffer buf;
    buf.reserve(65536);
    fmt::format_to(std::back_inserter(buf),
                   "source_id,target_id,source_formula,target_formula,source_smiles,"
                   "target_smiles,count,atom_transfer,self_loop\n");
    for (const auto& record : sorted) {
        fmt::format_to(std::back_inserter(buf), "{},{},{},{},{},{},{},{},{}\n",
                       record.source_id,
                       record.target_id,
                       csv_escape(*record.source_formula),
                       csv_escape(*record.target_formula),
                       csv_escape(*record.source_smiles),
                       csv_escape(*record.target_smiles),
                       record.count,
                       record.atom_transfer,
                       record.source_id == record.target_id ? 1 : 0);
        if (buf.size() >= 65536) flush_buf(fp, buf);
    }
    flush_buf(fp, buf);
    fclose(fp);
    transfer_edge_count = static_cast<int>(sorted.size());
    fmt::print("Saved {} raw transfer-flow edges to {}\n", sorted.size(), filepath);
}

void ReactionTracker::brief_report() const {
    fmt::print("\n=== Reaction Tracker Report ===\n");
    fmt::print("Total molecules tracked: {}\n", all_molecules.size());
    fmt::print("Active molecules: {}\n", active_molecules.size());
    fmt::print("Reaction events detected: {}\n", events.size());

    if (!events.empty()) {
        std::map<std::string, int> counts;
        for (const auto& event : events) {
            std::string key = join_formulas(event.reactants) + " -> " + join_formulas(event.products);
            counts[key] += 1;
        }
        std::vector<std::pair<std::string, int>> sorted(counts.begin(), counts.end());
        std::sort(sorted.begin(), sorted.end(),
                  [](const auto& a, const auto& b) { return a.second > b.second; });
        int limit = std::min<int>(10, static_cast<int>(sorted.size()));
        fmt::print("\nTop {} most common reactions:\n", limit);
        for (int i = 0; i < limit; ++i) {
            fmt::print("  {}: {} times\n", sorted[i].first, sorted[i].second);
        }
    }
}

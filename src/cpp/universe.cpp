#include <algorithm>
#include <atomic>
#include <exception>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>

#ifdef REAX_ENABLE_THREADS
#include <condition_variable>
#include <mutex>
#include <thread>
#endif

#include "argparser.h"
#include "fast_io.h"
#include "fmt/core.h"
#include "reax_counter.h"
#include "string_tools.h"
#include "universe.h"

Universe::Universe() {
    reaction_tracker = new ReactionTracker();
}

Universe::~Universe() {
    if (species_counter != nullptr) {
        delete species_counter;
        species_counter = nullptr;
    }

    if (bond_counter != nullptr) {
        delete bond_counter;
        bond_counter = nullptr;
    }

    if (ring_counter != nullptr) {
        delete ring_counter;
        ring_counter = nullptr;
    }

    if (atom_bonded_num_counter != nullptr) {
        delete atom_bonded_num_counter;
        atom_bonded_num_counter = nullptr;
    }

    if (reaction_tracker != nullptr) {
        delete reaction_tracker;
        reaction_tracker = nullptr;
    }
}

void Universe::flush() {}

#ifdef REAX_ENABLE_THREADS
namespace {

class PersistentBatchPool {
public:
    explicit PersistentBatchPool(int num_threads)
        : num_workers_(std::max(0, num_threads - 1)) {
        workers_.reserve(num_workers_);
        for (int i = 0; i < num_workers_; ++i) {
            workers_.emplace_back([this]() { worker_loop(); });
        }
    }

    ~PersistentBatchPool() {
        {
            std::lock_guard<std::mutex> lock(mtx_);
            stop_ = true;
            ++generation_;
        }
        cv_start_.notify_all();
        for (auto& t : workers_) {
            if (t.joinable()) t.join();
        }
    }

    void run_batch(std::size_t count, const std::function<void(std::size_t)>& fn) {
        if (count == 0) return;
        if (num_workers_ == 0 || count == 1) {
            for (std::size_t i = 0; i < count; ++i) fn(i);
            return;
        }
        {
            std::lock_guard<std::mutex> lock(mtx_);
            failure_ = nullptr;
            task_fn_ = &fn;
            task_count_ = count;
            next_idx_.store(0, std::memory_order_relaxed);
            active_workers_ = num_workers_;
            ++generation_;
        }
        cv_start_.notify_all();

        // Main thread also participates in the work
        execute_tasks();

        // Wait for all workers to finish this batch
        std::unique_lock<std::mutex> lock(mtx_);
        cv_done_.wait(lock, [this]() { return active_workers_ == 0; });
        if (failure_) std::rethrow_exception(failure_);
    }

private:
    void execute_tasks() {
        const auto& fn = *task_fn_;
        const std::size_t count = task_count_;
        while (true) {
            const std::size_t idx = next_idx_.fetch_add(1, std::memory_order_relaxed);
            if (idx >= count) break;
            try {
                fn(idx);
            } catch (...) {
                // Keep the batch and callback alive until all workers have stopped.
                std::lock_guard<std::mutex> lock(mtx_);
                if (!failure_) failure_ = std::current_exception();
                next_idx_.store(count, std::memory_order_relaxed);
                return;
            }
        }
    }

    void worker_loop() {
        std::size_t my_gen = 0;
        while (true) {
            {
                std::unique_lock<std::mutex> lock(mtx_);
                cv_start_.wait(lock, [this, my_gen]() { return generation_ != my_gen; });
                my_gen = generation_;
                if (stop_) return;
            }
            execute_tasks();
            {
                std::lock_guard<std::mutex> lock(mtx_);
                if (--active_workers_ == 0) {
                    cv_done_.notify_one();
                }
            }
        }
    }

    std::exception_ptr failure_;
    int num_workers_ = 0;
    std::vector<std::thread> workers_;
    std::mutex mtx_;
    std::condition_variable cv_start_;
    std::condition_variable cv_done_;
    const std::function<void(std::size_t)>* task_fn_ = nullptr;
    std::size_t task_count_ = 0;
    std::atomic<std::size_t> next_idx_{0};
    int active_workers_ = 0;
    std::size_t generation_ = 0;
    bool stop_ = false;
};

}  // namespace
#endif

void Universe::process_traj() {
    System::reset_type_registry();

    int curr_frame_id = 1;

    FILE* dumpxyz_file = nullptr;
    std::vector<std::string> dumpxyz_elements;
    if (FLAG_DUMP_XYZ) {
        const std::string raw_basename = std::filesystem::path(INPUT_FILE).stem().string();
        dumpxyz_file = create_file(raw_basename + ".marked.xyz");
        if (dumpxyz_file == nullptr) {
            fmt::print(stderr, "Error: could not create marked XYZ output\n");
            FLAG_DUMP_XYZ = false;
        }
    }

    const bool is_lammpstrj = ends_with(INPUT_FILE, ".lammpstrj");
    const bool is_xyz = ends_with(INPUT_FILE, ".xyz");

    std::size_t prev_atom_count = 0;
    bool have_prev_atom_count = false;

    // Keep partial frames out of both counters and reaction tracking.
    auto complete = [](const System& sys) {
        return !sys.atoms.empty() && sys.atoms.size() == static_cast<std::size_t>(sys.total_atoms);
    };
    auto warn_incomplete = [&](const System& sys) {
        if (sys.total_atoms <= 0) return;
        ++incomplete_frames;
        fmt::print(stderr, "Warning: skipping incomplete {} frame {} (expected {} atoms, read {})\n",
                   is_xyz ? "XYZ" : "LAMMPS dump", sys.frame_id, sys.total_atoms, sys.atoms.size());
    };
    auto finalize_frame_serial = [&](System* curr_system) {
        curr_system->frame_id = ++frames_processed;
        if (curr_system->frame_id == 1) {
            atoms_first_frame = curr_system->atoms.size();
            curr_system->is_first_frame = true;
        }
        atoms_last_frame = curr_system->atoms.size();
        curr_system->has_prev_atom_count = have_prev_atom_count;
        curr_system->prev_atom_count = prev_atom_count;
        prev_atom_count = curr_system->atoms.size();
        have_prev_atom_count = true;

        curr_system->commit_counters();

        if (FLAG_TRACK_REACTIONS && reaction_tracker != nullptr) {
            reaction_tracker->process_frame(curr_system->frame_id, curr_system->molecules);
        }

        if (FLAG_DUMP_STRUCTURE) {
            curr_system->dump_lammps_data();
        }

        if (FLAG_DUMP_XYZ && dumpxyz_file != nullptr &&
            (curr_system->frame_id - 1) % DUMP_XYZ_STEPS == 0) {
            if (dumpxyz_elements.empty()) {
                if (!INPUT_ELEMENT_TYPES.empty()) {
                    dumpxyz_elements = INPUT_ELEMENT_TYPES;
                } else {
                    for (const auto& pair : curr_system->type_itos) dumpxyz_elements.push_back(pair.second);
                }
                auto display_index = [](const std::string& element) {
                    auto found = std::find(ELEMENT_DISPLAY_ORDER.begin(), ELEMENT_DISPLAY_ORDER.end(),
                        element);
                    return (found == ELEMENT_DISPLAY_ORDER.end())
                               ? static_cast<int>(ELEMENT_DISPLAY_ORDER.size())
                               : static_cast<int>(found - ELEMENT_DISPLAY_ORDER.begin());
                };
                std::sort(dumpxyz_elements.begin(), dumpxyz_elements.end(),
                    [&](const std::string& a, const std::string& b) {
                        const int va = display_index(a);
                        const int vb = display_index(b);
                        if (va != vb) return va < vb;
                        return a < b;
                    });
                dumpxyz_elements.erase(
                    std::unique(dumpxyz_elements.begin(), dumpxyz_elements.end()), dumpxyz_elements.end());
            }
            curr_system->dump_xyz_marked(dumpxyz_file, dumpxyz_elements);
        }

        if (curr_system->is_first_frame) {
            fmt::print("Atom Types: ");
            for (auto& pair : curr_system->type_itos) {
                fmt::print("{}: {}, ", pair.first, pair.second);
            }
            fmt::print("\n");

            fmt::print("Bond radius: ");
            for (auto& pair : curr_system->bond_radius_sq) {
                fmt::print("{}-{} {:.3f}, ", curr_system->type_itos[pair.first.first],
                    curr_system->type_itos[pair.first.second], std::sqrt(pair.second));
            }
            fmt::print("\n");
        }

        curr_system->finish();
    };

#ifdef REAX_ENABLE_THREADS
    const bool use_parallel = (NUM_THREADS > 1);
#else
    const bool use_parallel = false;
#endif

    if (!use_parallel) {
        // Fast zero-copy single-threaded path (uses mmap when available, reuses one System)
        MmapFile mmap_file(INPUT_FILE);
        System curr_system;
        curr_system.set_counters(this->species_counter, this->bond_counter, this->ring_counter,
            this->atom_bonded_num_counter);

        auto run_one = [&](FastLineReader& r) {
            while (!r.eof()) {
                curr_system.reset_for_reuse();
                curr_system.frame_id = curr_frame_id;
                if (is_lammpstrj)
                    curr_system.load_lammpstrj(r);
                else if (is_xyz)
                    curr_system.load_xyz(r);

                if (!complete(curr_system)) {
                    warn_incomplete(curr_system);
                    if (curr_system.total_atoms > 0) ++curr_frame_id;
                    continue;
                }

                curr_system.process_this();
                curr_system.prepare_counters();
                finalize_frame_serial(&curr_system);
                curr_frame_id++;
            }
        };

        if (mmap_file.valid()) {
            FastLineReader mem_reader(mmap_file.data(), mmap_file.size());
            run_one(mem_reader);
        } else {
            FastLineReader input_file(INPUT_FILE);
            if (input_file.is_open()) run_one(input_file);
        }
    }
#ifdef REAX_ENABLE_THREADS
    else {
        MmapFile mmap_file(INPUT_FILE);
        const bool use_mmap = mmap_file.valid();
        const char* mmap_cur = use_mmap ? mmap_file.data() : nullptr;
        const char* mmap_end = use_mmap ? (mmap_file.data() + mmap_file.size()) : nullptr;
        std::unique_ptr<FastLineReader> fallback_reader;
        if (!use_mmap) {
            fallback_reader = std::make_unique<FastLineReader>(INPUT_FILE);
        }

        // Reuse a fixed pool of NUM_THREADS System objects across all batches
        // to eliminate per-frame mmap/munmap page-faulting and allocator contention.
        const std::size_t batch_cap = static_cast<std::size_t>(NUM_THREADS);
        std::vector<std::unique_ptr<System>> batch_systems(batch_cap);
        for (std::size_t i = 0; i < batch_cap; ++i) {
            batch_systems[i] = std::make_unique<System>();
            batch_systems[i]->set_counters(this->species_counter, this->bond_counter, this->ring_counter,
                this->atom_bonded_num_counter);
        }

        // Process frame 1 synchronously to establish deterministic global element type IDs
        if ((use_mmap && mmap_cur < mmap_end) ||
            (!use_mmap && fallback_reader && fallback_reader->is_open() && !fallback_reader->eof())) {
            System* first_sys = batch_systems[0].get();
            first_sys->reset_for_reuse();
            first_sys->frame_id = curr_frame_id;

            if (use_mmap) {
                RawFrameSlice s1;
                bool ok = is_lammpstrj ? slice_lammpstrj_frame(mmap_cur, mmap_end, s1)
                                       : (is_xyz ? slice_xyz_frame(mmap_cur, mmap_end, s1) : false);
                if (ok) {
                    FastLineReader mem_reader(s1.data, s1.size);
                    if (is_lammpstrj) first_sys->load_lammpstrj(mem_reader);
                    else if (is_xyz) first_sys->load_xyz(mem_reader);
                }
            } else {
                if (is_lammpstrj) first_sys->load_lammpstrj(*fallback_reader);
                else if (is_xyz) first_sys->load_xyz(*fallback_reader);
            }

            if (complete(*first_sys)) {
                first_sys->process_this();
                first_sys->prepare_counters();
                finalize_frame_serial(first_sys);
                curr_frame_id++;
            } else {
                warn_incomplete(*first_sys);
                if (first_sys->total_atoms > 0) ++curr_frame_id;
            }
        }

        PersistentBatchPool pool(NUM_THREADS);
        std::vector<RawFrameSlice> mmap_slices(batch_cap);
        std::vector<std::string> raw_frames(use_mmap ? 0 : batch_cap);
        std::vector<int> batch_frame_ids(batch_cap, 0);
        std::vector<uint8_t> batch_valid(batch_cap, 0);

        while ((use_mmap && mmap_cur < mmap_end) ||
               (!use_mmap && fallback_reader && fallback_reader->is_open() && !fallback_reader->eof())) {
            std::size_t batch_count = 0;
            while (batch_count < batch_cap) {
                bool ok = false;
                if (use_mmap) {
                    if (mmap_cur >= mmap_end) break;
                    if (is_lammpstrj)
                        ok = slice_lammpstrj_frame(mmap_cur, mmap_end, mmap_slices[batch_count]);
                    else if (is_xyz)
                        ok = slice_xyz_frame(mmap_cur, mmap_end, mmap_slices[batch_count]);
                } else {
                    if (fallback_reader->eof()) break;
                    if (is_lammpstrj)
                        ok = read_raw_lammpstrj_frame(*fallback_reader, raw_frames[batch_count]);
                    else if (is_xyz)
                        ok = read_raw_xyz_frame(*fallback_reader, raw_frames[batch_count]);
                }
                if (!ok) break;
                batch_frame_ids[batch_count] = curr_frame_id++;
                batch_valid[batch_count] = 0;
                ++batch_count;
            }
            if (batch_count == 0) break;

            pool.run_batch(batch_count, [&](std::size_t idx) {
                System* sys = batch_systems[idx].get();
                sys->reset_for_reuse();
                sys->frame_id = batch_frame_ids[idx];

                const char* buf_ptr = use_mmap ? mmap_slices[idx].data : raw_frames[idx].data();
                const std::size_t buf_len = use_mmap ? mmap_slices[idx].size : raw_frames[idx].size();
                FastLineReader mem_reader(buf_ptr, buf_len);
                if (is_lammpstrj)
                    sys->load_lammpstrj(mem_reader);
                else if (is_xyz)
                    sys->load_xyz(mem_reader);

                if (complete(*sys)) {
                    sys->process_this();
                    sys->prepare_counters();
                    batch_valid[idx] = 1;
                }
            });

            for (std::size_t idx = 0; idx < batch_count; ++idx) {
                if (batch_valid[idx]) {
                    finalize_frame_serial(batch_systems[idx].get());
                } else {
                    warn_incomplete(*batch_systems[idx]);
                }
            }
        }
    }
#endif

    fmt::print("\n\n");

    if (dumpxyz_file != nullptr) {
        fclose(dumpxyz_file);
        dumpxyz_file = nullptr;
    }

    species_counter->analyze_frame_species();
    if (FLAG_TRACK_REACTIONS && reaction_tracker != nullptr) {
        reaction_tracker->finalize(frames_processed);
        reaction_tracker->ensure_event_pairs();
    }

#ifdef REAX_ENABLE_THREADS
    if (use_parallel) {
        std::vector<std::function<void()>> save_tasks;
        save_tasks.emplace_back([&]() { species_counter->save_species_count(); });
        save_tasks.emplace_back([&]() { species_counter->save_molecules(); });
        if (FLAG_TRACK_REACTIONS && reaction_tracker != nullptr) {
            save_tasks.emplace_back([&]() { reaction_tracker->save_raw_events("reaction_events.csv"); });
            save_tasks.emplace_back([&]() { reaction_tracker->save_raw_event_pairs("reaction_event_pairs.csv"); });
            save_tasks.emplace_back([&]() { reaction_tracker->save_transfer_flow("transfer_flow.csv"); });
        }
        PersistentBatchPool save_pool(std::min<int>(NUM_THREADS, static_cast<int>(save_tasks.size())));
        save_pool.run_batch(save_tasks.size(), [&](std::size_t i) { save_tasks[i](); });
    } else
#endif
    {
        species_counter->save_species_count();
        species_counter->save_molecules();
        if (FLAG_TRACK_REACTIONS && reaction_tracker != nullptr) {
            reaction_tracker->save_raw_events("reaction_events.csv");
            reaction_tracker->save_raw_event_pairs("reaction_event_pairs.csv");
            reaction_tracker->save_transfer_flow("transfer_flow.csv");
        }
    }
}

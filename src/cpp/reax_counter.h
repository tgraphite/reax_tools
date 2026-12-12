#pragma once
#include <fmt/format.h>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <map>
#include <string>
#include <vector>

#include "argparser.h"
#include "string_tools.h"

template <typename T> class Counter {
private:
    std::map<std::string, std::vector<T>> entry_frame_values;
    int nframes = 0;

public:
    Counter() = default;

    void import_frame_values(const int& frame_id, const std::map<std::string, T>& entry_values) {
        size_t index = frame_id - 1; // frame_id starts from 1

        for (const auto& [entry, value] : entry_values) {
            if (entry_frame_values.find(entry) == entry_frame_values.end()) {
                std::vector<T> new_frame_values;
                new_frame_values.resize(index + 1, T());
                entry_frame_values[entry] = new_frame_values;
            }

            if (entry_frame_values[entry].size() < index + 1) {
                entry_frame_values[entry].resize(index + 1, T());
            }

            entry_frame_values[entry][index] = value;
        }
    }
    void save_file(const std::string& basename) {
        if (entry_frame_values.empty())
            return;

        FILE* fp = create_file(basename);
        if (fp == nullptr) return;

        fmt::memory_buffer buf;
        buf.reserve(65536);

        // Write header
        fmt::format_to(std::back_inserter(buf), "frame");

        std::vector<const std::vector<T>*> cols;
        cols.reserve(entry_frame_values.size());
        size_t max_frames = 0;
        for (const auto& pair : entry_frame_values) {
            fmt::format_to(std::back_inserter(buf), ",{}", pair.first);
            cols.push_back(&pair.second);
            if (pair.second.size() > max_frames)
                max_frames = pair.second.size();
        }
        buf.push_back('\n');

        // Write each frame
        for (size_t i = 0; i < max_frames; ++i) {
            fmt::format_to(std::back_inserter(buf), "{}", i + 1);
            for (const auto* col : cols) {
                if (i < col->size())
                    fmt::format_to(std::back_inserter(buf), ",{}", (*col)[i]);
                else
                    fmt::format_to(std::back_inserter(buf), ",{}", T());
            }
            buf.push_back('\n');
            if (buf.size() >= 65536) {
                std::fwrite(buf.data(), 1, buf.size(), fp);
                buf.clear();
            }
        }
        if (buf.size() > 0) std::fwrite(buf.data(), 1, buf.size(), fp);

        fclose(fp);
    }
};

struct SpeciesRecord {
    std::uint64_t id = 0;
    std::string formula;
    std::string smiles;  // empty for formula-level fallback
};

struct SpeciesCountEntry {
    SpeciesRecord record;
    int count = 0;
};

class SpeciesCounter {
private:
    std::map<std::uint64_t, SpeciesRecord> records;
    std::map<std::uint64_t, std::vector<int>> counts;
    int nframes = 0;

public:
    SpeciesCounter() = default;
    ~SpeciesCounter() = default;

    void import_frame_species(int frame_id, const std::vector<SpeciesRecord>& frame_species);
    void import_frame_species_counts(int frame_id, const std::vector<SpeciesCountEntry>& frame_counts);
    void analyze_frame_species();
    void save_species_count();
    void save_molecules();
    void brief_report();

    std::size_t species_count() const { return records.size(); }
    std::size_t formula_count() const;
};

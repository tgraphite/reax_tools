#include "system.h"

#include <assert.h>

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <iomanip>
#include <limits>
#include <mutex>
#include <queue>
#include <sstream>
#include <string_view>

#include "argparser.h"
#include "bonding/reduce.hpp"
#include "cell_list.h"
#include "fmt/format.h"
#include "reax_counter.h"
#include "smiles.h"
#include "universe.h"
#include "vec_algorithms.h"

std::mutex species_counter_mutex;
std::mutex type_registry_mutex;

namespace {

// Type ids must be stable for the whole trajectory.  Otherwise a frame whose
// first atom happens to be O assigns type 1 to O, and a later frame whose first
// atom is H reassigns type 1 to H, so a sequence of --dump files no longer
// agrees on element names.
std::map<std::string, int> global_type_stoi;
std::map<int, std::string> global_type_itos;
bool global_type_registry_initialized = false;

struct PropertyColumn {
    std::string name;
    char type = 'R';
    int count = 1;
    int offset = 0;
};

bool is_number_sv(std::string_view sv) {
    double dummy = 0.0;
    return fast_parse_double(sv, dummy);
}

// Parse an extended-XYZ comment line into key=value pairs.  Quoted values may
// contain spaces; bracket values may contain commas/spaces.  Unknown keys are
// ignored by the caller.
void parse_key_values(std::string_view line, std::map<std::string, std::string>& out) {
    std::size_t i = 0;
    while (i < line.size()) {
        while (i < line.size() && std::isspace(static_cast<unsigned char>(line[i]))) ++i;
        if (i >= line.size() || line[i] == '#') break;

        const std::size_t key_start = i;
        while (i < line.size() && line[i] != '=' && !std::isspace(static_cast<unsigned char>(line[i]))) ++i;
        std::string key(line.substr(key_start, i - key_start));
        while (i < line.size() && std::isspace(static_cast<unsigned char>(line[i]))) ++i;
        if (i >= line.size() || line[i] != '=') {
            while (i < line.size() && !std::isspace(static_cast<unsigned char>(line[i]))) ++i;
            continue;
        }
        ++i;
        while (i < line.size() && std::isspace(static_cast<unsigned char>(line[i]))) ++i;

        std::string value;
        if (i < line.size() && line[i] == '"') {
            ++i;
            while (i < line.size()) {
                const char ch = line[i];
                if (ch == '\\' && i + 1 < line.size()) {
                    value += line[i + 1];
                    i += 2;
                    continue;
                }
                if (ch == '"') {
                    ++i;
                    break;
                }
                value += ch;
                ++i;
            }
        }
        else if (i < line.size() && line[i] == '[') {
            int depth = 0;
            while (i < line.size()) {
                const char ch = line[i];
                value += ch;
                if (ch == '[') ++depth;
                if (ch == ']') {
                    --depth;
                    if (depth == 0) {
                        ++i;
                        break;
                    }
                }
                ++i;
            }
        }
        else {
            while (i < line.size() && !std::isspace(static_cast<unsigned char>(line[i]))) {
                value += line[i];
                ++i;
            }
        }
        if (!key.empty()) out[key] = std::move(value);
    }
}

std::vector<std::string> list_tokens(std::string value) {
    for (char& ch : value) {
        if (ch == '[' || ch == ']' || ch == ',') ch = ' ';
    }
    return split_by_space(value);
}

bool parse_double_list(const std::string& value, std::vector<double>& out) {
    out.clear();
    for (const auto& token : list_tokens(value)) {
        double v = 0.0;
        if (!fast_parse_double(token, v)) return false;
        out.push_back(v);
    }
    return !out.empty();
}

bool parse_bool_list(const std::string& value, std::array<bool, 3>& out) {
    const auto tokens = list_tokens(value);
    if (tokens.size() != 3) return false;
    for (int i = 0; i < 3; ++i) {
        std::string t = tokens[i];
        for (char& ch : t) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
        if (t == "T" || t == "TRUE" || t == "1") out[i] = true;
        else if (t == "F" || t == "FALSE" || t == "0") out[i] = false;
        else return false;
    }
    return true;
}

std::vector<PropertyColumn> parse_properties(const std::string& value) {
    std::vector<PropertyColumn> columns;
    const auto parts = split(value, ":");
    int offset = 0;
    for (std::size_t i = 0; i + 2 < parts.size(); i += 3) {
        PropertyColumn column;
        column.name = parts[i];
        column.type = parts[i + 1].empty() ? 'R' : parts[i + 1][0];
        int c = 1;
        if (fast_parse_int(parts[i + 2], c)) column.count = std::max(1, c);
        else column.count = 1;
        column.offset = offset;
        offset += column.count;
        columns.push_back(column);
    }
    return columns;
}

int find_column(const std::vector<PropertyColumn>& columns, std::initializer_list<const char*> names) {
    for (const char* name : names) {
        for (const auto& column : columns) {
            if (column.name == name) return column.offset;
        }
    }
    return -1;
}

int find_column_count(const std::vector<PropertyColumn>& columns, std::initializer_list<const char*> names) {
    for (const char* name : names) {
        for (const auto& column : columns) {
            if (column.name == name) return column.count;
        }
    }
    return 0;
}

bool looks_like_atom_line_sv(std::string_view line) {
    if (line.empty() || line[0] == '#' || line.find('=') != std::string_view::npos) return false;
    std::string_view tok[8];
    const int n = split_ws_sv(line.data(), line.data() + line.size(), tok, 8);
    if (n < 4) return false;
    return is_number_sv(tok[1]) && is_number_sv(tok[2]) && is_number_sv(tok[3]);
}

std::string normalize_single_symbol(const std::string& element) {
    if (element.empty() || element == "X" || element == "x") return "*";
    std::string out = element;
    out[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(out[0])));
    for (std::size_t i = 1; i < out.size(); ++i) {
        out[i] = static_cast<char>(std::tolower(static_cast<unsigned char>(out[i])));
    }
    return out;
}

inline void append_int_str(std::string& out, int v) {
    char buf[16];
    char* p = buf;
    while (v > 0) {
        *p++ = static_cast<char>('0' + (v % 10));
        v /= 10;
    }
    while (p > buf) out.push_back(*--p);
}

}  // namespace

System::System() { set_types(); }

System::~System() {
    // atom_storage, bond_storage, mol_storage own all objects and free cleanly in bulk.
    molecules.clear();
    bonds.clear();
    atoms.clear();
}

void System::reset_for_reuse() {
    to_destroy = false;
    has_boundaries = false;
    is_first_frame = false;
    is_last_frame = false;
    total_atoms = 0;
    frame_id = 0;
    neigh_radius = 0.0f;
    hash = 0;
    cell = Cell{};
    atom_storage.clear();
    bond_storage.clear();
    mol_storage.clear();
    atoms.clear();
    molecules.clear();
    rings.clear();
    bonds.clear();
    ring_counts.clear();
    bond_radius_sq.clear();
    bond_type_counts.clear();
    prev_sys = nullptr;
    has_prev_atom_count = false;
    prev_atom_count = 0;
    set_types();
}

void System::load_xyz(FastLineReader& reader) {
    const char* lb = nullptr;
    const char* le = nullptr;
    total_atoms = 0;

    std::string_view tok[32];

    // Find the atom-count line.  A frame is read per call, so the reader is
    // left exactly after this frame's atoms.
    while (reader.next_line(lb, le)) {
        const int ntok = split_ws_sv(lb, le, tok, 4);
        if (ntok == 0 || tok[0][0] == '#') continue;
        if (ntok == 1 && is_uint_sv(tok[0])) {
            fast_parse_int(tok[0], total_atoms);
            break;
        }
    }
    if (total_atoms <= 0) return;

    atom_storage.reserve(total_atoms);
    atoms.reserve(total_atoms);
    bonds.reserve(static_cast<std::size_t>(total_atoms) * 3);
    molecules.reserve(static_cast<std::size_t>(total_atoms) / 2 + 1);

    if (!reader.next_line(lb, le)) return;
    std::string comment(lb, static_cast<std::size_t>(le - lb));

    // A few legacy XYZ files omit the comment line.  Detect that case and
    // treat the line as the first atom rather than silently dropping it.
    bool pending_atom_line = false;
    std::string first_atom_line;
    if (looks_like_atom_line_sv(comment)) {
        pending_atom_line = true;
        first_atom_line = std::move(comment);
        comment.clear();
    }

    std::map<std::string, std::string> header;
    parse_key_values(comment, header);

    std::array<double, 3> origin{{0.0, 0.0, 0.0}};
    auto origin_it = header.find("Origin");
    if (origin_it != header.end()) {
        std::vector<double> values;
        if (parse_double_list(origin_it->second, values) && values.size() >= 3) {
            origin = {values[0], values[1], values[2]};
        }
    }

    Cell frame_cell;
    std::array<bool, 3> pbc{{false, false, false}};
    bool lattice_present = false;

    auto lattice_it = header.find("Lattice");
    if (lattice_it != header.end()) {
        std::vector<double> values;
        if (parse_double_list(lattice_it->second, values)) {
            if (values.size() == 3) {
                frame_cell.set_lattice_diagonal({values[0], values[1], values[2]}, origin, {true, true, true});
                lattice_present = true;
            }
            else if (values.size() == 9) {
                const bool two_dimensional =
                    std::count(lattice_it->second.begin(), lattice_it->second.end(), '[') >= 2;
                if (two_dimensional) {
                    frame_cell.set_vectors({values[0], values[3], values[6]},
                        {values[1], values[4], values[7]}, {values[2], values[5], values[8]}, origin,
                        {true, true, true});
                }
                else {
                    frame_cell.set_lattice9({values[0], values[1], values[2], values[3], values[4], values[5],
                                                values[6], values[7], values[8]},
                        origin, {true, true, true});
                }
                lattice_present = true;
            }
            else {
                fmt::print(stderr, "Warning: Lattice must contain 3 or 9 values, got {}\n", values.size());
            }
        }
        else {
            fmt::print(stderr, "Warning: could not parse Lattice value\n");
        }
    }

    if (lattice_present) {
        pbc = {true, true, true};
        auto pbc_it = header.find("pbc");
        if (pbc_it != header.end()) {
            std::array<bool, 3> parsed{{true, true, true}};
            if (parse_bool_list(pbc_it->second, parsed)) pbc = parsed;
            else fmt::print(stderr, "Warning: could not parse pbc value\n");
        }
        frame_cell.periodic = pbc;
    }
    else {
        frame_cell.origin = origin;
        frame_cell.periodic = {false, false, false};
        frame_cell.valid = false;
        frame_cell.orthogonal = false;
    }

    cell = frame_cell;
    has_boundaries = cell.valid && cell.any_periodic();
    if (lattice_present && !cell.valid) {
        fmt::print(stderr, "Warning: singular Lattice, disabling periodic boundaries\n");
    }

    std::vector<PropertyColumn> columns;
    auto properties_it = header.find("Properties");
    if (properties_it != header.end()) columns = parse_properties(properties_it->second);
    if (columns.empty()) {
        columns = {{"species", 'S', 1, 0}, {"pos", 'R', 3, 1}};
    }

    const int species_column = find_column(columns, {"species", "element", "type"});
    const int pos_column = find_column(columns, {"pos", "positions"});
    const int id_column = find_column(columns, {"id"});
    if (species_column < 0 || pos_column < 0 ||
        find_column_count(columns, {"pos", "positions"}) != 3) {
        fmt::print(stderr, "Error: extended XYZ requires species and pos properties\n");
        return;
    }

    int required_columns = 0;
    for (const auto& column : columns) {
        required_columns = std::max(required_columns, column.offset + column.count);
    }
    const int max_needed_tok = std::min(32, std::max(required_columns, std::max({species_column, pos_column + 2, id_column}) + 1));

    // Fast small flat cache for string -> type_id lookup
    struct TypeCacheEntry {
        std::string name;
        int type_id;
        int max_val;
    };
    std::vector<TypeCacheEntry> type_cache;
    type_cache.reserve(16);
    for (const auto& [tid, tname] : type_itos) {
        auto vit = ELEMENT_MAX_VALENCIES.find(tname);
        int mv = (vit == ELEMENT_MAX_VALENCIES.end()) ? 4 : vit->second;
        type_cache.push_back({tname, tid, mv});
        if (static_cast<int>(type_names.size()) <= tid) {
            type_names.resize(tid + 1);
            type_max_valence.resize(tid + 1, 4);
        }
        type_names[tid] = tname;
        type_max_valence[tid] = mv;
    }

    auto resolve_type_sv = [&](std::string_view sv, int& out_tid, int& out_mv) -> const std::string& {
        for (const auto& e : type_cache) {
            if (e.name == sv) {
                out_tid = e.type_id;
                out_mv = e.max_val;
                return e.name;
            }
        }
        std::string name(sv);
        int tid = 0;
        auto found = type_stoi.find(name);
        if (found != type_stoi.end()) {
            tid = found->second;
        } else {
            tid = System::register_type(name);
            type_itos[tid] = name;
            type_stoi[name] = tid;
            total_types = std::max(total_types, tid);
        }
        auto vit = ELEMENT_MAX_VALENCIES.find(name);
        int mv = (vit == ELEMENT_MAX_VALENCIES.end()) ? 4 : vit->second;
        if (static_cast<int>(type_names.size()) <= tid) {
            type_names.resize(tid + 1);
            type_max_valence.resize(tid + 1, 4);
        }
        type_names[tid] = name;
        type_max_valence[tid] = mv;
        type_cache.push_back({std::move(name), tid, mv});
        out_tid = tid;
        out_mv = mv;
        return type_cache.back().name;
    };

    const bool do_wrap = cell.valid;
    int atom_count = 0;
    while (atom_count < total_atoms) {
        if (pending_atom_line) {
            lb = first_atom_line.data();
            le = lb + first_atom_line.size();
            pending_atom_line = false;
        } else if (!reader.next_line(lb, le)) {
            break;
        }

        const int ntok = split_ws_sv(lb, le, tok, max_needed_tok);
        if (ntok == 0 || tok[0][0] == '#') continue;
        if (ntok < required_columns && required_columns <= 32) {
            fmt::print(stderr, "Error: XYZ atom line has {} columns, expected at least {}\n", ntok,
                required_columns);
            return;
        }

        const std::string_view raw_type = tok[species_column];
        int type_id = 0;
        int max_val = 4;
        const std::string* type_name_ptr = nullptr;
        if (is_uint_sv(raw_type)) {
            fast_parse_int(raw_type, type_id);
            if (type_id <= 0 || type_id >= static_cast<int>(type_names.size()) || type_names[type_id].empty()) {
                fmt::print(stderr,
                    "Error: numeric XYZ type {} has no element mapping; provide --types/-t\n", type_id);
                return;
            }
            type_name_ptr = &type_names[type_id];
            max_val = type_max_valence[type_id];
        } else {
            type_name_ptr = &resolve_type_sv(raw_type, type_id, max_val);
        }

        int atom_id = atom_count + 1;
        if (id_column >= 0) fast_parse_int(tok[id_column], atom_id);

        double x = 0.0, y = 0.0, z = 0.0;
        fast_parse_double(tok[pos_column], x);
        fast_parse_double(tok[pos_column + 1], y);
        fast_parse_double(tok[pos_column + 2], z);

        std::array<double, 3> relative{{x - origin[0], y - origin[1], z - origin[2]}};
        if (do_wrap) relative = cell.wrap_relative(relative);

        atom_storage.emplace_back(
            atom_id, atom_count, type_id, max_val,
            std::array<float, 3>{{static_cast<float>(relative[0]), static_cast<float>(relative[1]),
                                  static_cast<float>(relative[2])}},
            *type_name_ptr);
        atoms.push_back(&atom_storage.back());
        ++atom_count;
    }
}

void System::load_lammpstrj(FastLineReader& reader) {
    const char* lb = nullptr;
    const char* le = nullptr;
    total_atoms = 0;

    std::vector<std::string> atom_columns;
    bool got_box = false;
    bool triclinic = false;
    std::array<bool, 3> pbc{{true, true, true}};
    double xlo_bound = 0.0, xhi_bound = 0.0;
    double ylo_bound = 0.0, yhi_bound = 0.0;
    double zlo_bound = 0.0, zhi_bound = 0.0;
    double xy = 0.0, xz = 0.0, yz = 0.0;

    std::string_view tok[32];

    while (reader.next_line(lb, le)) {
        const int ntok = split_ws_sv(lb, le, tok, 32);
        if (ntok < 2 || tok[0] != "ITEM:") continue;

        if (tok[1] == "TIMESTEP") {
            reader.next_line(lb, le);
            continue;
        }
        if (tok[1] == "NUMBER") {
            if (!reader.next_line(lb, le)) break;
            std::string_view ctok[4];
            if (split_ws_sv(lb, le, ctok, 4) == 0) break;
            fast_parse_int(ctok[0], total_atoms);
            atom_storage.reserve(total_atoms);
            atoms.reserve(total_atoms);
            bonds.reserve(static_cast<std::size_t>(total_atoms) * 3);
            molecules.reserve(static_cast<std::size_t>(total_atoms) / 2 + 1);
            continue;
        }
        if (tok[1] == "BOX") {
            if (ntok < 4 || tok[2] != "BOUNDS") continue;
            if (tok[3] == "general") {
                fmt::print(stderr,
                    "Error: general triclinic LAMMPS dump boxes are not supported; "
                    "write a restricted triclinic dump instead\n");
                return;
            }

            triclinic = false;
            for (int i = 0; i < ntok; ++i) {
                if (tok[i] == "xy") { triclinic = true; break; }
            }
            const int boundary_start = 3 + (triclinic ? 3 : 0);
            for (int i = 0; i < 3; ++i) {
                const int pos = boundary_start + i;
                if (pos < ntok && !tok[pos].empty()) {
                    const char flag = static_cast<char>(std::tolower(static_cast<unsigned char>(tok[pos][0])));
                    // Both faces must be periodic. Fixed and shrink-wrapped
                    // faces (f, s, m and mixed pairs) never use a periodic image.
                    const auto boundary = tok[pos];
                    const bool periodic = flag == 'p' && (boundary.size() == 1 ||
                        (boundary.size() == 2 && std::tolower(static_cast<unsigned char>(boundary[1])) == 'p'));
                    if (!periodic && (boundary.size() > 2 ||
                        boundary.find_first_not_of("fsmFSM") != std::string_view::npos)) {
                        fmt::print(stderr, "Warning: unknown LAMMPS boundary '{}' in frame {}, "
                                           "treating axis {} as non-periodic\n", boundary, frame_id, i);
                    }
                    pbc[i] = periodic;
                }
            }

            for (int dim = 0; dim < 3; ++dim) {
                if (!reader.next_line(lb, le)) {
                    fmt::print(stderr, "Error: truncated LAMMPS dump BOX BOUNDS\n");
                    return;
                }
                std::string_view btok[6];
                const int nb = split_ws_sv(lb, le, btok, 6);
                if (nb < (triclinic ? 3 : 2)) {
                    fmt::print(stderr, "Error: invalid LAMMPS dump BOX BOUNDS line\n");
                    return;
                }
                if (dim == 0) {
                    fast_parse_double(btok[0], xlo_bound);
                    fast_parse_double(btok[1], xhi_bound);
                    if (triclinic) fast_parse_double(btok[2], xy);
                } else if (dim == 1) {
                    fast_parse_double(btok[0], ylo_bound);
                    fast_parse_double(btok[1], yhi_bound);
                    if (triclinic) fast_parse_double(btok[2], xz);
                } else {
                    fast_parse_double(btok[0], zlo_bound);
                    fast_parse_double(btok[1], zhi_bound);
                    if (triclinic) fast_parse_double(btok[2], yz);
                }
            }
            got_box = true;
            continue;
        }
        if (tok[1] == "ATOMS") {
            atom_columns.clear();
            for (int i = 2; i < ntok; ++i) atom_columns.emplace_back(tok[i]);
            break;
        }
    }

    if (total_atoms <= 0 || atom_columns.empty()) return;
    if (!got_box) {
        fmt::print(stderr, "Error: LAMMPS dump frame has no BOX BOUNDS\n");
        return;
    }

    const double xlo = xlo_bound - std::min({0.0, xy, xz, xy + xz});
    const double xhi = xhi_bound - std::max({0.0, xy, xz, xy + xz});
    const double ylo = ylo_bound - std::min({0.0, yz});
    const double yhi = yhi_bound - std::max({0.0, yz});
    const double zlo = zlo_bound;
    const double zhi = zhi_bound;

    Cell frame_cell;
    frame_cell.set_lammps_restricted(xhi - xlo, yhi - ylo, zhi - zlo, xy, xz, yz, {xlo, ylo, zlo}, pbc);
    cell = frame_cell;
    has_boundaries = cell.valid && cell.any_periodic();
    if (!cell.valid) {
        fmt::print(stderr, "Error: singular LAMMPS dump box\n");
        return;
    }

    auto column_index = [&](const std::string& name) -> int {
        auto found = std::find(atom_columns.begin(), atom_columns.end(), name);
        if (found == atom_columns.end()) return -1;
        return static_cast<int>(found - atom_columns.begin());
    };

    const int id_column = column_index("id");
    const int type_column = column_index("type");
    const int element_column = column_index("element");
    if (type_column < 0 && element_column < 0) {
        fmt::print(stderr, "Error: LAMMPS dump ATOMS has neither type nor element column\n");
        return;
    }

    enum class CoordMode { CARTESIAN, CARTESIAN_UNWRAPPED, SCALED, SCALED_UNWRAPPED };
    CoordMode coord_mode = CoordMode::CARTESIAN;
    int x_column = -1, y_column = -1, z_column = -1;

    const int xsu = column_index("xsu"), ysu = column_index("ysu"), zsu = column_index("zsu");
    const int xs = column_index("xs"), ys = column_index("ys"), zs = column_index("zs");
    const int xu = column_index("xu"), yu = column_index("yu"), zu = column_index("zu");
    const int xc = column_index("x"), yc = column_index("y"), zc = column_index("z");

    if (xsu >= 0 && ysu >= 0 && zsu >= 0) {
        coord_mode = CoordMode::SCALED_UNWRAPPED;
        x_column = xsu; y_column = ysu; z_column = zsu;
    } else if (xs >= 0 && ys >= 0 && zs >= 0) {
        coord_mode = CoordMode::SCALED;
        x_column = xs; y_column = ys; z_column = zs;
    } else if (xu >= 0 && yu >= 0 && zu >= 0) {
        coord_mode = CoordMode::CARTESIAN_UNWRAPPED;
        x_column = xu; y_column = yu; z_column = zu;
    } else if (xc >= 0 && yc >= 0 && zc >= 0) {
        coord_mode = CoordMode::CARTESIAN;
        x_column = xc; y_column = yc; z_column = zc;
    } else {
        fmt::print(stderr, "Error: LAMMPS dump ATOMS has no complete x/y/z column set\n");
        return;
    }

    int required_columns = 0;
    for (int index : {id_column, type_column, element_column, x_column, y_column, z_column}) {
        required_columns = std::max(required_columns, index + 1);
    }

    struct TypeCacheEntry {
        std::string name;
        int type_id;
        int max_val;
    };
    std::vector<TypeCacheEntry> type_cache;
    type_cache.reserve(16);
    for (const auto& [tid, tname] : type_itos) {
        auto vit = ELEMENT_MAX_VALENCIES.find(tname);
        int mv = (vit == ELEMENT_MAX_VALENCIES.end()) ? 4 : vit->second;
        type_cache.push_back({tname, tid, mv});
        if (static_cast<int>(type_names.size()) <= tid) {
            type_names.resize(tid + 1);
            type_max_valence.resize(tid + 1, 4);
        }
        type_names[tid] = tname;
        type_max_valence[tid] = mv;
    }

    auto resolve_type_sv = [&](std::string_view sv, int& out_tid, int& out_mv) -> const std::string& {
        for (const auto& e : type_cache) {
            if (e.name == sv) {
                out_tid = e.type_id;
                out_mv = e.max_val;
                return e.name;
            }
        }
        std::string name(sv);
        int tid = 0;
        auto found = type_stoi.find(name);
        if (found != type_stoi.end()) {
            tid = found->second;
        } else {
            tid = System::register_type(name);
            type_itos[tid] = name;
            type_stoi[name] = tid;
            total_types = std::max(total_types, tid);
        }
        auto vit = ELEMENT_MAX_VALENCIES.find(name);
        int mv = (vit == ELEMENT_MAX_VALENCIES.end()) ? 4 : vit->second;
        if (static_cast<int>(type_names.size()) <= tid) {
            type_names.resize(tid + 1);
            type_max_valence.resize(tid + 1, 4);
        }
        type_names[tid] = name;
        type_max_valence[tid] = mv;
        type_cache.push_back({std::move(name), tid, mv});
        out_tid = tid;
        out_mv = mv;
        return type_cache.back().name;
    };

    int atoms_count = 0;
    while (atoms_count < total_atoms) {
        if (!reader.next_line(lb, le)) break;
        const int ntok = split_ws_sv(lb, le, tok, 32);
        if (ntok == 0) continue;
        if (ntok < required_columns) {
            fmt::print(stderr, "Error: LAMMPS dump atom line has {} columns, expected at least {}\n",
                ntok, required_columns);
            return;
        }

        int atom_id = atoms_count + 1;
        if (id_column >= 0) fast_parse_int(tok[id_column], atom_id);

        int type_id = 0;
        int max_val = 4;
        const std::string* type_name_ptr = nullptr;

        if (type_column >= 0) {
            const std::string_view raw_type = tok[type_column];
            if (is_uint_sv(raw_type)) {
                fast_parse_int(raw_type, type_id);
                if (type_id > 0 && type_id < static_cast<int>(type_names.size()) && !type_names[type_id].empty()) {
                    type_name_ptr = &type_names[type_id];
                    max_val = type_max_valence[type_id];
                } else if (element_column >= 0) {
                    type_name_ptr = &resolve_type_sv(tok[element_column], type_id, max_val);
                } else {
                    fmt::print(stderr,
                        "Error: LAMMPS dump type {} has no element mapping; provide --types/-t\n", type_id);
                    return;
                }
            } else {
                type_name_ptr = &resolve_type_sv(raw_type, type_id, max_val);
            }
        } else {
            type_name_ptr = &resolve_type_sv(tok[element_column], type_id, max_val);
        }

        double c0 = 0.0, c1 = 0.0, c2 = 0.0;
        fast_parse_double(tok[x_column], c0);
        fast_parse_double(tok[y_column], c1);
        fast_parse_double(tok[z_column], c2);
        std::array<double, 3> relative{{0.0, 0.0, 0.0}};

        if (coord_mode == CoordMode::SCALED || coord_mode == CoordMode::SCALED_UNWRAPPED) {
            std::array<double, 3> fractional{{c0, c1, c2}};
            if (coord_mode == CoordMode::SCALED) {
                for (int i = 0; i < 3; ++i) {
                    if (cell.periodic[i]) fractional[i] -= std::floor(fractional[i]);
                }
            }
            relative = cell.cartesian(fractional);
        } else {
            relative = {c0 - cell.origin[0], c1 - cell.origin[1], c2 - cell.origin[2]};
            if (coord_mode == CoordMode::CARTESIAN) {
                relative = cell.wrap_relative(relative);
            }
        }

        atom_storage.emplace_back(
            atom_id, atoms_count, type_id, max_val,
            std::array<float, 3>{{static_cast<float>(relative[0]), static_cast<float>(relative[1]),
                                  static_cast<float>(relative[2])}},
            *type_name_ptr);
        atoms.push_back(&atom_storage.back());
        ++atoms_count;
    }
}

void Molecule::update_topology_fast(const std::vector<std::string>& type_names,
                                    const std::vector<int>& type_display_order,
                                    std::vector<int>& local_atom_index_scratch) {
    const std::size_t n_atoms = mol_atoms.size();
    const std::size_t n_types = type_names.size();

    // Direct formula construction (zero parse_formula round-trip)
    int small_counts[64];
    std::vector<int> dyn_counts;
    int* counts = small_counts;
    if (n_types <= 64) {
        std::memset(small_counts, 0, n_types * sizeof(int));
    } else {
        dyn_counts.assign(n_types, 0);
        counts = dyn_counts.data();
    }

    for (Atom* a : mol_atoms) {
        counts[a->type_id]++;
        a->belong_molecule = this;
    }

    formula.clear();
    if (FLAG_DUMP_XYZ) types_nums.clear();
    for (int tid : type_display_order) {
        const int c = counts[tid];
        if (c > 0) {
            formula += type_names[tid];
            if (c > 1) append_int_str(formula, c);
            if (FLAG_DUMP_XYZ) types_nums[type_names[tid]] = c;
        }
    }

    // Fast path: 1-atom molecule (radicals/monoatomic species)
    if (n_atoms == 1) {
        smiles = "[";
        smiles += normalize_single_symbol(mol_atoms[0]->type_name);
        smiles += "]";
        structure_id = reax_smiles::smiles_id(smiles);
        hash = reax_string_hash(formula);
        return;
    }

    // >200 atoms: formula-level identity, no SMILES (kerogen/polymer regime).
    if (n_atoms > reax_smiles::kMaxSmilesAtoms) {
        smiles.clear();
        structure_id = reax_smiles::formula_id(formula);
        hash = reax_string_hash(formula);
        return;
    }

    // Fast path for 1-heavy-atom and 2-heavy-atom molecules (covers ~90% of MD species)
    auto is_H_atom = [](const Atom* a) -> bool {
        return a->type_name.size() == 1 && (a->type_name[0] == 'H' || a->type_name[0] == 'h');
    };
    Atom* heavy[2] = {nullptr, nullptr};
    int heavy_count = 0;
    for (Atom* a : mol_atoms) {
        if (is_H_atom(a) && a->bonded_atoms.size() == 1 && !is_H_atom(a->bonded_atoms[0])) {
            continue;  // suppressed terminal H
        }
        if (heavy_count < 2) heavy[heavy_count] = a;
        ++heavy_count;
        if (heavy_count > 2) break;
    }

    auto append_heavy_tok = [](std::string& out, const std::string& sym, int deg) {
        int chg = 0;
        if (sym.size() == 1) {
            if (sym[0] == 'N' && deg > 3) chg = deg - 3;
            else if (sym[0] == 'O' && deg > 2) chg = deg - 2;
        }
        out.push_back('[');
        out += sym;
        if (chg > 0) {
            out.push_back('+');
            if (chg > 1) append_int_str(out, chg);
        }
        out.push_back(']');
    };

    if (heavy_count == 1) {
        Atom* h0 = heavy[0];
        const std::string sym = normalize_single_symbol(h0->type_name);
        const int hc = static_cast<int>(n_atoms) - 1;
        smiles.clear();
        smiles.reserve(8 + static_cast<std::size_t>(hc) * 5);
        append_heavy_tok(smiles, sym, static_cast<int>(h0->bonded_atoms.size()));
        for (int i = 0; i < hc; ++i) smiles += "([H])";
        structure_id = reax_smiles::smiles_id(smiles);
        hash = reax_string_hash(formula);
        return;
    }

    if (heavy_count == 2 && heavy[0]->bonded_atoms.contains(heavy[1])) {
        Atom* h0 = heavy[0];
        Atom* h1 = heavy[1];
        const std::string sym0 = normalize_single_symbol(h0->type_name);
        const std::string sym1 = normalize_single_symbol(h1->type_name);
        const int deg0 = static_cast<int>(h0->bonded_atoms.size());
        const int deg1 = static_cast<int>(h1->bonded_atoms.size());
        const int hc0 = deg0 - 1;
        const int hc1 = deg1 - 1;

        auto emit_pair = [&](const std::string& sa, int dega, int hca,
                             const std::string& sb, int degb, int hcb) {
            std::string s;
            s.reserve(16 + static_cast<std::size_t>(hca + hcb) * 5);
            append_heavy_tok(s, sa, dega);
            for (int i = 0; i < hca; ++i) s += "([H])";
            append_heavy_tok(s, sb, degb);
            for (int i = 0; i < hcb; ++i) s += "([H])";
            return s;
        };

        int cmp = 0;
        if (sym0 != sym1) cmp = (sym0 < sym1) ? -1 : 1;
        else if (hc0 != hc1) cmp = (hc0 < hc1) ? -1 : 1;

        if (cmp < 0) {
            smiles = emit_pair(sym0, deg0, hc0, sym1, deg1, hc1);
        } else if (cmp > 0) {
            smiles = emit_pair(sym1, deg1, hc1, sym0, deg0, hc0);
        } else {
            std::string s01 = emit_pair(sym0, deg0, hc0, sym1, deg1, hc1);
            std::string s10 = emit_pair(sym1, deg1, hc1, sym0, deg0, hc0);
            smiles = (s01 < s10) ? std::move(s01) : std::move(s10);
        }
        structure_id = reax_smiles::smiles_id(smiles);
        hash = reax_string_hash(formula);
        return;
    }

    // Sort atoms by id for deterministic SMILES input
    std::vector<Atom*> sorted_atoms = mol_atoms;
    std::sort(sorted_atoms.begin(), sorted_atoms.end(),
        [](const Atom* a, const Atom* b) { return a->id < b->id; });

    std::vector<reax_smiles::Atom> smiles_atoms;
    smiles_atoms.reserve(n_atoms);
    for (int i = 0; i < static_cast<int>(n_atoms); ++i) {
        Atom* a = sorted_atoms[i];
        local_atom_index_scratch[a->index] = i;
        const std::string& element = a->type_name;
        const int valence = static_cast<int>(a->bonded_atoms.size());
        int charge = 0;
        if (element.size() == 1) {
            if (element[0] == 'N' && valence > 3) charge = valence - 3;
            else if (element[0] == 'O' && valence > 2) charge = valence - 2;
        }
        smiles_atoms.push_back({i, element, charge});
    }

    std::vector<reax_smiles::Bond> smiles_bonds;
    smiles_bonds.reserve(mol_bonds.size());
    for (const Bond* bond : mol_bonds) {
        const int i = local_atom_index_scratch[bond->atom_i->index];
        const int j = local_atom_index_scratch[bond->atom_j->index];
        smiles_bonds.push_back({i, j});
    }
    std::sort(smiles_bonds.begin(), smiles_bonds.end(), [](const auto& a, const auto& b) {
        if (a.i != b.i) return a.i < b.i;
        return a.j < b.j;
    });

    reax_smiles::Result result = reax_smiles::canonical_smiles(smiles_atoms, smiles_bonds);
    if (result.fallback || result.smiles.empty()) {
        smiles.clear();
        structure_id = reax_smiles::formula_id(formula);
    } else {
        smiles = std::move(result.smiles);
        structure_id = reax_smiles::smiles_id(smiles);
    }

    hash = reax_string_hash(formula);
}

void Molecule::update_topology() {
    types_nums.clear();
    std::string mol_formula;
    for (auto& mol_atom : mol_atoms) {
        types_nums[mol_atom->type_name]++;
    }
    for (auto& pair : types_nums) {
        mol_formula += fmt::format("{}{}", pair.first, pair.second);
    }
    formula = rename_formula(mol_formula, ELEMENT_DISPLAY_ORDER);

    if (mol_atoms.size() > reax_smiles::kMaxSmilesAtoms) {
        smiles.clear();
        structure_id = reax_smiles::formula_id(formula);
        hash = reax_string_hash(formula);
        for (auto& atom : mol_atoms) atom->belong_molecule = this;
        return;
    }

    std::vector<Atom*> atoms = mol_atoms;
    std::sort(atoms.begin(), atoms.end(),
        [](const Atom* a, const Atom* b) { return a->id < b->id; });

    std::map<const Atom*, int> atom_index;
    for (int i = 0; i < static_cast<int>(atoms.size()); ++i) {
        atom_index[atoms[i]] = i;
    }

    std::vector<reax_smiles::Atom> smiles_atoms;
    smiles_atoms.reserve(atoms.size());
    for (int i = 0; i < static_cast<int>(atoms.size()); ++i) {
        const std::string& element = atoms[i]->type_name;
        int valence = static_cast<int>(atoms[i]->bonded_atoms.size());
        int charge = 0;
        if (element == "N" && valence > 3) charge = valence - 3;
        else if (element == "O" && valence > 2) charge = valence - 2;
        smiles_atoms.push_back({i, element, charge});
    }

    std::vector<reax_smiles::Bond> smiles_bonds;
    smiles_bonds.reserve(mol_bonds.size());
    for (const Bond* bond : mol_bonds) {
        auto i = atom_index.find(bond->atom_i);
        auto j = atom_index.find(bond->atom_j);
        if (i == atom_index.end() || j == atom_index.end()) continue;
        smiles_bonds.push_back({i->second, j->second});
    }
    std::sort(smiles_bonds.begin(), smiles_bonds.end(), [](const auto& a, const auto& b) {
        if (a.i != b.i) return a.i < b.i;
        return a.j < b.j;
    });

    reax_smiles::Result result = reax_smiles::canonical_smiles(smiles_atoms, smiles_bonds);
    if (result.fallback || result.smiles.empty()) {
        smiles.clear();
        structure_id = reax_smiles::formula_id(formula);
    } else {
        smiles = result.smiles;
        structure_id = reax_smiles::smiles_id(smiles);
    }

    hash = reax_string_hash(formula);
    for (auto& atom : mol_atoms) {
        atom->belong_molecule = this;
    }
}

void System::reset_type_registry() {
    std::lock_guard<std::mutex> lock(type_registry_mutex);
    global_type_stoi.clear();
    global_type_itos.clear();
    int type_id = 0;
    for (const auto& name : INPUT_ELEMENT_TYPES) {
        if (name.empty() || global_type_stoi.find(name) != global_type_stoi.end()) continue;
        ++type_id;
        global_type_stoi[name] = type_id;
        global_type_itos[type_id] = name;
    }
    global_type_registry_initialized = true;
}

int System::register_type(const std::string& name) {
    std::lock_guard<std::mutex> lock(type_registry_mutex);
    if (!global_type_registry_initialized) {
        global_type_stoi.clear();
        global_type_itos.clear();
        int type_id = 0;
        for (const auto& n : INPUT_ELEMENT_TYPES) {
            if (n.empty() || global_type_stoi.find(n) != global_type_stoi.end()) continue;
            ++type_id;
            global_type_stoi[n] = type_id;
            global_type_itos[type_id] = n;
        }
        global_type_registry_initialized = true;
    }
    auto found = global_type_stoi.find(name);
    if (found != global_type_stoi.end()) return found->second;

    int next_id = 1;
    if (!global_type_itos.empty()) next_id = global_type_itos.rbegin()->first + 1;
    global_type_stoi[name] = next_id;
    global_type_itos[next_id] = name;
    return next_id;
}

void System::set_types() {
    std::lock_guard<std::mutex> lock(type_registry_mutex);
    if (!global_type_registry_initialized) {
        global_type_stoi.clear();
        global_type_itos.clear();
        int type_id = 0;
        for (const auto& n : INPUT_ELEMENT_TYPES) {
            if (n.empty() || global_type_stoi.find(n) != global_type_stoi.end()) continue;
            ++type_id;
            global_type_stoi[n] = type_id;
            global_type_itos[type_id] = n;
        }
        global_type_registry_initialized = true;
    }

    type_stoi = global_type_stoi;
    type_itos = global_type_itos;
    total_types = type_itos.empty() ? 0 : type_itos.rbegin()->first;

    for (const auto& pair : type_itos) {
        const std::string& name = pair.second;
        if (ELEMENT_MAX_VALENCIES.find(name) == ELEMENT_MAX_VALENCIES.end()) {
            ELEMENT_MAX_VALENCIES[name] = 4;
        }
    }
}

void System::finish() {
    std::string header = fmt::format("{:<8} {:<8} {:<8} {:<8}", "Frame", "Atoms", "Bonds", "Mols");
    std::string formatting = "{:<8} {:<8} {:<8} {:<8} {}";

    std::string ring_str = "";

    if (!FLAG_NO_RINGS) {
        for (int i = MIN_RING_SIZE; i <= MAX_RING_SIZE; i++) {
            header += fmt::format(" R{:<5}", i);

            if (ring_counts.find(i) != ring_counts.end()) {
                ring_str += fmt::format(" {:<6}", ring_counts[i]);
            }
            else {
                ring_str += fmt::format(" {:<6}", 0);
            }
        }
    }

    bool should_print_frame = frame_id <= 10 || (frame_id <= 100 && frame_id % 10 == 0) || frame_id % 100 == 0;

    if (frame_id <= 1) {
        fmt::print(header);
        fmt::print("\n");
    }

    if (should_print_frame) {
        fmt::print(formatting, frame_id, atoms.size(), bonds.size(), molecules.size(), ring_str);
        fmt::print("\n");
    }

    static int has_warned_pbc = 5;
    if (!this->has_boundaries && has_warned_pbc > 0) {
        fmt::print("**** WARNING **** : No PBC info, cost much more time and results may be inaccurate!\n");
        has_warned_pbc--;
    }
    else if (!this->has_boundaries && has_warned_pbc == 0) {
        fmt::print("**** WARNING **** : No more PBC warnings, you'd better know what you are doing!\n");
        has_warned_pbc--;
    }

    static int has_warned_atom_lost = 5;
    const bool check_prev = has_prev_atom_count || (prev_sys != nullptr);
    const std::size_t prev_n = has_prev_atom_count ? prev_atom_count : (prev_sys ? prev_sys->atoms.size() : 0);
    if (check_prev) {
        if (prev_n != atoms.size() && has_warned_atom_lost > 0) {
            fmt::print("**** WARNING **** : Detected ATOM LOST, reactions may be inaccurate!\n");
            has_warned_atom_lost--;
        }
        else if (prev_n != atoms.size() && has_warned_atom_lost == 0) {
            fmt::print("**** WARNING **** : No more ATOM LOST warnings, you'd better know what you are doing!\n");
            has_warned_atom_lost--;
        }
    }
}

void System::search_neigh_naive() {
    const float radius_sq = neigh_radius * neigh_radius;
    const std::size_t n = atoms.size();
    const bool use_cell = cell.valid;

    for (std::size_t i = 0; i < n; ++i) {
        Atom* ai = atoms[i];
        const auto ri = ai->coord;
        for (std::size_t j = i + 1; j < n; ++j) {
            Atom* aj = atoms[j];
            const float d2 = use_cell ? cell.distance_sq(ri, aj->coord) : distance_sq(ri, aj->coord);
            if (d2 <= radius_sq) {
                ai->neighs.push_back({aj, d2});
                aj->neighs.push_back({ai, d2});
            }
        }
    }
}

void System::search_neigh_cell_list() {
    Cell_list cell_list(atoms, neigh_radius, cell);
    cell_list.search_all_neighbors();
}

void System::search_neigh() {
    if (cell.valid) {
        search_neigh_cell_list();
    }
    else {
        search_neigh_naive();
    }
}

void System::build_bonds_by_radius() {
    // All candidate edges compete on equal terms, irrespective of atom order.
    using Edge = bm::Edge;
    const int stride = type_stride;
    const auto n = atoms.size();
    std::vector<int> degree(n, 0);
    auto valid = [&](Atom* a, Atom* b, float d2) {
        return a->max_valence > 0 && b->max_valence > 0 && !type_is_X[a->type_id] && !type_is_X[b->type_id] &&
               d2 < bond_rsq_flat[a->type_id * stride + b->type_id];
    };
    auto accept = [&](int i, int j) {
        Atom* a = atoms[i];
        Atom* b = atoms[j];
        bond_storage.emplace_back(a, b);
        Bond* bond = &bond_storage.back();
        bond_counts_flat[a->type_id * stride + b->type_id]++;
        bonds.push_back(bond);
        a->bonds.push_back(bond);
        b->bonds.push_back(bond);
        a->bonded_atoms.push_back(b);
        b->bonded_atoms.push_back(a);
    };
    for (auto* a : atoms) {
        for (auto [b, d2] : a->neighs)
            if (valid(a, b, d2))
                ++degree[a->index];
    }
    std::vector<Edge> disputed;
    for (auto* a : atoms)
        for (auto [b, d2] : a->neighs) {
            int i = a->index, j = b->index;
            if (i >= j || !valid(a, b, d2))
                continue;
            if (degree[i] <= a->max_valence && degree[j] <= b->max_valence) {
                accept(i, j);
            } else {
                double cutoff2 = bond_rsq_flat[a->type_id * stride + b->type_id];
                int w = std::max(1, static_cast<int>(std::llround(1e6 * (1. - d2 / cutoff2))));
                disputed.push_back({i, j, w});
            }
        }
    // Only vertices with more candidates than slots couple decisions.
    if (!disputed.empty()) {
        std::vector<int> parent(n, -1);
        auto root = [&](int i) {
            while (parent[i] >= 0) {
                if (parent[parent[i]] >= 0)
                    parent[i] = parent[parent[i]];
                i = parent[i];
            }
            return i;
        };
        auto overloaded = [&](int i) { return degree[i] > atoms[i]->max_valence; };
        for (auto e : disputed)
            if (overloaded(e.i) && overloaded(e.j)) {
                int i = root(e.i), j = root(e.j);
                if (i != j) {
                    if (parent[i] > parent[j])
                        std::swap(i, j);
                    parent[i] += parent[j];
                    parent[j] = i;
                }
            }
        std::unordered_map<int, std::vector<Edge>> groups;
        for (auto e : disputed)
            groups[root(overloaded(e.i) ? e.i : e.j)].push_back(e);
        std::vector<int> local(n, -1);
        for (auto& [root_id, group] : groups) {
            // Convert in place. ids maps each local vertex back to an atom.
            std::vector<int> ids, capacity;
            for (auto& [i, j, w] : group) {
                for (int k : {i, j})
                    if (local[k] < 0) {
                        local[k] = ids.size();
                        ids.push_back(k);
                        capacity.push_back(atoms[k]->max_valence);
                    }
                i = local[i];
                j = local[j];
            }
            const auto selected = reduced::select(capacity, group);
            for (std::size_t k = 0; k < group.size(); ++k) {
                if (selected[k])
                    accept(ids[group[k].i], ids[group[k].j]);
            }
            for (int v : ids)
                local[v] = -1;
        }
    }
    for (int i = 1; i <= total_types; i++)
        for (int j = 1; j <= total_types; j++)
            bond_type_counts[{i, j}] = static_cast<float>(bond_counts_flat[i * stride + j]);
}

void System::build_molecules() {
    const std::size_t n = atoms.size();
    std::vector<uint8_t> visited(n, 0);
    std::vector<Atom*> stack;
    stack.reserve(64);
    int new_mol_id = 0;

    for (Atom* start_atom : atoms) {
        if (visited[start_atom->index]) continue;

        ++new_mol_id;
        mol_storage.emplace_back(new_mol_id);
        Molecule* new_mol = &mol_storage.back();

        visited[start_atom->index] = 1;
        stack.push_back(start_atom);

        while (!stack.empty()) {
            Atom* curr = stack.back();
            stack.pop_back();
            new_mol->mol_atoms.push_back(curr);
            new_mol->atom_ids.push_back(curr->id);

            for (Bond* bond : curr->bonds) {
                if (bond->atom_i == curr) {
                    new_mol->mol_bonds.push_back(bond);
                }
                Atom* other = (bond->atom_i == curr) ? bond->atom_j : bond->atom_i;
                if (!visited[other->index]) {
                    visited[other->index] = 1;
                    stack.push_back(other);
                }
            }
        }

        molecules.push_back(new_mol);
    }

    // Weighing bonds: greedy bond-order assignment within valence constraints.
    std::vector<int> atom_valence_residual(n);
    for (Atom* atom : atoms) {
        atom_valence_residual[atom->index] = atom->max_valence - static_cast<int>(atom->bonded_atoms.size());
    }

    for (Molecule* molecule : molecules) {
        if (molecule->mol_atoms.size() <= 1) continue;

        while (true) {
            int current_weight_gain = 0;
            for (Bond* bond : molecule->mol_bonds) {
                const int idx_i = bond->atom_i->index;
                const int idx_j = bond->atom_j->index;
                if (atom_valence_residual[idx_i] > 0 && atom_valence_residual[idx_j] > 0) {
                    current_weight_gain += 2;
                    bond->order++;
                    atom_valence_residual[idx_i]--;
                    atom_valence_residual[idx_j]--;
                }
            }
            if (current_weight_gain == 0) break;
        }
    }

    // Build type display order once per frame
    std::vector<int> type_display_order;
    type_display_order.reserve(total_types);
    for (int tid = 1; tid <= total_types; ++tid) {
        if (tid < static_cast<int>(type_names.size()) && !type_names[tid].empty()) {
            type_display_order.push_back(tid);
        }
    }
    auto display_index = [&](int tid) -> int {
        const std::string& elem = type_names[tid];
        auto it = std::find(ELEMENT_DISPLAY_ORDER.begin(), ELEMENT_DISPLAY_ORDER.end(), elem);
        return (it == ELEMENT_DISPLAY_ORDER.end())
                   ? static_cast<int>(ELEMENT_DISPLAY_ORDER.size())
                   : static_cast<int>(it - ELEMENT_DISPLAY_ORDER.begin());
    };
    std::sort(type_display_order.begin(), type_display_order.end(), [&](int a, int b) {
        const int da = display_index(a);
        const int db = display_index(b);
        if (da != db) return da < db;
        return type_names[a] < type_names[b];
    });

    std::vector<int> local_atom_index_scratch(n, -1);
    for (Molecule* molecule : molecules) {
        if (molecule->atom_ids.size() > 1) {
            std::sort(molecule->atom_ids.begin(), molecule->atom_ids.end());
        }
        molecule->update_topology_fast(type_names, type_display_order, local_atom_index_scratch);
    }
}

void System::dump_lammps_data() {
    if ((frame_id - 1) % DUMP_STEPS != 0) return;

    const std::string file_basename = fmt::format("frame_{}.data", frame_id);
    FILE* file = create_file(file_basename);
    if (file == nullptr) return;

    std::set<std::array<int, 3>> angles;
    std::set<std::array<int, 4>> dihedrals;

    auto neighboring_ids = [](Atom* atom, int exclude_id) {
        std::vector<int> ids;
        ids.reserve(atom->bonds.size());
        for (Bond* bond : atom->bonds) {
            Atom* other = (bond->atom_i == atom) ? bond->atom_j : bond->atom_i;
            if (other->id != exclude_id) ids.push_back(other->id);
        }
        std::sort(ids.begin(), ids.end());
        return ids;
    };

    for (Atom* atom : atoms) {
        const auto ids = neighboring_ids(atom, -1);
        for (std::size_t i = 0; i < ids.size(); ++i) {
            for (std::size_t j = i + 1; j < ids.size(); ++j) {
                angles.insert({ids[i], atom->id, ids[j]});
            }
        }
    }
    for (Bond* bond : bonds) {
        const auto left = neighboring_ids(bond->atom_i, bond->atom_j->id);
        const auto right = neighboring_ids(bond->atom_j, bond->atom_i->id);
        for (int a : left) {
            for (int b : right) {
                std::array<int, 4> forward{{a, bond->atom_i->id, bond->atom_j->id, b}};
                std::array<int, 4> reverse{{b, bond->atom_j->id, bond->atom_i->id, a}};
                dihedrals.insert(std::min(forward, reverse));
            }
        }
    }

    const auto dump_ids = molecule_dump_ids();
    Cell data_cell;
    std::array<std::array<double, 3>, 3> rotation{{{{1.0, 0.0, 0.0}}, {{0.0, 1.0, 0.0}}, {{0.0, 0.0, 1.0}}}};
    bool have_cell = false;
    std::array<double, 3> shift{{0.0, 0.0, 0.0}};

    if (cell.valid) {
        have_cell = cell.to_restricted(data_cell, rotation);
        if (!have_cell) {
            fmt::print(stderr, "Warning: could not convert cell to LAMMPS restricted form; using bounding box\n");
        }
    }

    if (!have_cell) {
        std::array<double, 3> lower{{std::numeric_limits<double>::max(), std::numeric_limits<double>::max(),
                                     std::numeric_limits<double>::max()}};
        std::array<double, 3> upper{{-std::numeric_limits<double>::max(), -std::numeric_limits<double>::max(),
                                     -std::numeric_limits<double>::max()}};
        for (Atom* atom : atoms) {
            for (int i = 0; i < 3; ++i) {
                lower[i] = std::min(lower[i], static_cast<double>(atom->coord[i]));
                upper[i] = std::max(upper[i], static_cast<double>(atom->coord[i]));
            }
        }
        if (atoms.empty()) {
            lower = {0.0, 0.0, 0.0};
            upper = {1.0, 1.0, 1.0};
        }
        const double margin = 0.5;
        std::array<double, 3> lengths{{0.0, 0.0, 0.0}};
        for (int i = 0; i < 3; ++i) {
            lengths[i] = std::max(upper[i] - lower[i] + 2.0 * margin, 2.0 * margin);
            shift[i] = -lower[i] + margin;
        }
        data_cell.set_lattice_diagonal(lengths, {0.0, 0.0, 0.0}, {false, false, false});
    }

    auto data_coord = [&](Atom* atom) {
        std::array<double, 3> coord{{static_cast<double>(atom->coord[0]), static_cast<double>(atom->coord[1]),
                                     static_cast<double>(atom->coord[2])}};
        if (have_cell) {
            const auto H = rotation;
            return std::array<double, 3>{{H[0][0] * coord[0] + H[0][1] * coord[1] + H[0][2] * coord[2],
                                          H[1][0] * coord[0] + H[1][1] * coord[1] + H[1][2] * coord[2],
                                          H[2][0] * coord[0] + H[2][1] * coord[1] + H[2][2] * coord[2]}};
        }
        return std::array<double, 3>{{coord[0] + shift[0], coord[1] + shift[1], coord[2] + shift[2]}};
    };

    int ntypes = total_types;
    for (const auto& pair : type_itos) ntypes = std::max(ntypes, pair.first);
    ntypes = std::max(ntypes, 1);

    fmt::print(file, "# LAMMPS data file written by reax_tools\n\n");
    fmt::print(file, "{} atoms\n", atoms.size());
    fmt::print(file, "{} bonds\n", bonds.size());
    fmt::print(file, "{} angles\n", angles.size());
    fmt::print(file, "{} dihedrals\n", dihedrals.size());
    fmt::print(file, "{} atom types\n", ntypes);
    fmt::print(file, "1 bond types\n");
    fmt::print(file, "1 angle types\n");
    fmt::print(file, "1 dihedral types\n\n");

    const double lx = data_cell.a[0];
    const double ly = data_cell.b[1];
    const double lz = data_cell.c[2];
    const double xy = data_cell.b[0];
    const double xz = data_cell.c[0];
    const double yz = data_cell.c[1];
    if (data_cell.is_restricted_orthogonal()) {
        fmt::print(file, "{} {} xlo xhi\n", 0.0, lx);
        fmt::print(file, "{} {} ylo yhi\n", 0.0, ly);
        fmt::print(file, "{} {} zlo zhi\n", 0.0, lz);
    }
    else {
        fmt::print(file, "{} {} {} xlo xhi xy\n", 0.0, lx, xy);
        fmt::print(file, "{} {} {} ylo yhi xz\n", 0.0, ly, xz);
        fmt::print(file, "{} {} {} zlo zhi yz\n", 0.0, lz, yz);
    }

    fmt::print(file, "\nMasses\n\n");
    for (int type_id = 1; type_id <= ntypes; ++type_id) {
        std::string symbol;
        auto found = type_itos.find(type_id);
        if (found != type_itos.end()) symbol = found->second;
        auto mass_it = ELEMENT_MASS.find(symbol);
        const double mass = (mass_it == ELEMENT_MASS.end()) ? 1.0 : mass_it->second;
        fmt::print(file, "{} {:.6f} # {}\n", type_id, mass, symbol.empty() ? "X" : symbol);
    }

    fmt::print(file, "\nAtoms # full\n\n");
    if (FLAG_MARK_RING_ATOMS) {
        std::vector<Atom*> sorted_atoms = atoms;
        std::sort(sorted_atoms.begin(), sorted_atoms.end(),
            [](const Atom* a, const Atom* b) { return a->id < b->id; });
        for (Atom* atom : sorted_atoms) {
            const auto coord = data_coord(atom);
            fmt::print(file, "{} {} {} 0.0 {:>.6f} {:>.6f} {:>.6f} 0 0 0\n", atom->id, atom->ringsize,
                atom->type_id, coord[0], coord[1], coord[2]);
        }
    }
    else {
        for (Molecule* molecule : molecules_by_size()) {
            const int molid = dump_ids.at(molecule);
            std::vector<Atom*> sorted_atoms = molecule->mol_atoms;
            std::sort(sorted_atoms.begin(), sorted_atoms.end(),
                [](const Atom* a, const Atom* b) { return a->id < b->id; });
            for (Atom* atom : sorted_atoms) {
                const auto coord = data_coord(atom);
                fmt::print(file, "{} {} {} 0.0 {:>.6f} {:>.6f} {:>.6f} 0 0 0\n", atom->id, molid,
                    atom->type_id, coord[0], coord[1], coord[2]);
            }
        }
    }

    fmt::print(file, "\nBonds\n\n");
    for (std::size_t i = 0; i < bonds.size(); ++i) {
        fmt::print(file, "{} 1 {} {}\n", i + 1, bonds[i]->atom_i->id, bonds[i]->atom_j->id);
    }

    if (!angles.empty()) {
        fmt::print(file, "\nAngles\n\n");
        int angle_id = 0;
        for (const auto& angle : angles) {
            fmt::print(file, "{} 1 {} {} {}\n", ++angle_id, angle[0], angle[1], angle[2]);
        }
    }

    if (!dihedrals.empty()) {
        fmt::print(file, "\nDihedrals\n\n");
        int dihedral_id = 0;
        for (const auto& dihedral : dihedrals) {
            fmt::print(file, "{} 1 {} {} {} {}\n", ++dihedral_id, dihedral[0], dihedral[1], dihedral[2],
                dihedral[3]);
        }
    }

    fmt::print(file, "\n");
    fclose(file);
}

std::vector<Molecule*> System::molecules_by_size() const {
    std::vector<Molecule*> sorted = molecules;
    auto min_atom_id = [](const Molecule* molecule) {
        return molecule->atom_ids.empty() ? std::numeric_limits<int>::max() : molecule->atom_ids.front();
    };
    std::sort(sorted.begin(), sorted.end(), [&](const Molecule* a, const Molecule* b) {
        if (a->mol_atoms.size() != b->mol_atoms.size()) return a->mol_atoms.size() > b->mol_atoms.size();
        if (a->formula != b->formula) return a->formula < b->formula;
        return min_atom_id(a) < min_atom_id(b);
    });
    return sorted;
}

std::map<const Molecule*, int> System::molecule_dump_ids() const {
    std::map<const Molecule*, int> ids;
    int next_id = 1;
    for (const Molecule* molecule : molecules_by_size()) {
        ids[molecule] = next_id++;
    }
    return ids;
}

void System::dump_xyz_marked(FILE* file, const std::vector<std::string>& element_columns) {
    if (file == nullptr) return;
    if ((frame_id - 1) % DUMP_XYZ_STEPS != 0) return;

    const auto dump_ids = molecule_dump_ids();
    std::map<const Molecule*, double> molecule_mass;
    for (const Molecule* molecule : molecules) {
        double mass = 0.0;
        for (const Atom* atom : molecule->mol_atoms) {
            auto found = ELEMENT_MASS.find(atom->type_name);
            mass += (found == ELEMENT_MASS.end()) ? 0.0 : found->second;
        }
        molecule_mass[molecule] = mass;
    }

    Cell output_cell;
    std::array<double, 3> shift{{0.0, 0.0, 0.0}};
    bool preserve_origin = false;

    if (cell.valid) {
        output_cell = cell;
        preserve_origin = std::fabs(cell.origin[0]) > 1.0e-12 || std::fabs(cell.origin[1]) > 1.0e-12 ||
                          std::fabs(cell.origin[2]) > 1.0e-12;
    }
    else {
        std::array<double, 3> lower{{std::numeric_limits<double>::max(), std::numeric_limits<double>::max(),
                                     std::numeric_limits<double>::max()}};
        std::array<double, 3> upper{{-std::numeric_limits<double>::max(), -std::numeric_limits<double>::max(),
                                     -std::numeric_limits<double>::max()}};
        for (const Atom* atom : atoms) {
            for (int i = 0; i < 3; ++i) {
                const double value = static_cast<double>(atom->coord[i]) + cell.origin[i];
                lower[i] = std::min(lower[i], value);
                upper[i] = std::max(upper[i], value);
            }
        }
        if (atoms.empty()) {
            lower = {0.0, 0.0, 0.0};
            upper = {1.0, 1.0, 1.0};
        }
        const double margin = 0.5;
        std::array<double, 3> lengths{{0.0, 0.0, 0.0}};
        for (int i = 0; i < 3; ++i) {
            lengths[i] = std::max(upper[i] - lower[i] + 2.0 * margin, 2.0 * margin);
            shift[i] = -lower[i] + margin;
        }
        output_cell.set_lattice_diagonal(lengths, {0.0, 0.0, 0.0}, {false, false, false});
    }

    std::string properties = "species:S:1:pos:R:3:id:I:1:molecule:I:1:molsize:I:1:ringsize:I:1:formula:S:1:molmass:R:1";
    for (const auto& element : element_columns) {
        properties += fmt::format(":mol{}:I:1", element);
    }

    fmt::print(file, "{}\n", atoms.size());
    fmt::print(file,
        "Lattice=\"{:.8f} {:.8f} {:.8f} {:.8f} {:.8f} {:.8f} {:.8f} {:.8f} {:.8f}\" "
        "Properties={} pbc=\"{} {} {}\"",
        output_cell.a[0], output_cell.a[1], output_cell.a[2], output_cell.b[0], output_cell.b[1],
        output_cell.b[2], output_cell.c[0], output_cell.c[1], output_cell.c[2], properties,
        output_cell.periodic[0] ? "T" : "F", output_cell.periodic[1] ? "T" : "F",
        output_cell.periodic[2] ? "T" : "F");
    if (preserve_origin) {
        fmt::print(file, " Origin=\"{:.8f} {:.8f} {:.8f}\"", cell.origin[0], cell.origin[1], cell.origin[2]);
    }
    fmt::print(file, " frame={}\n", frame_id);

    for (const Atom* atom : atoms) {
        const Molecule* molecule = atom->belong_molecule;
        const int molid = molecule ? dump_ids.at(molecule) : 0;
        const int molsize = molecule ? static_cast<int>(molecule->mol_atoms.size()) : 1;
        const double molmass = molecule ? molecule_mass.at(molecule) : 0.0;
        std::string formula = molecule ? molecule->formula : "unknown";
        if (formula.empty()) formula = "unknown";

        std::array<double, 3> coord{{static_cast<double>(atom->coord[0]), static_cast<double>(atom->coord[1]),
                                     static_cast<double>(atom->coord[2])}};
        if (cell.valid) {
            coord[0] += cell.origin[0];
            coord[1] += cell.origin[1];
            coord[2] += cell.origin[2];
        }
        else {
            coord[0] += shift[0];
            coord[1] += shift[1];
            coord[2] += shift[2];
        }

        fmt::print(file, "{} {:.8f} {:.8f} {:.8f} {} {} {} {} {} {:.6f}", atom->type_name, coord[0], coord[1],
            coord[2], atom->id, molid, molsize, atom->ringsize, formula, molmass);
        for (const auto& element : element_columns) {
            int count = 0;
            if (molecule) {
                auto found = molecule->types_nums.find(element);
                if (found != molecule->types_nums.end()) count = found->second;
            }
            fmt::print(file, " {}", count);
        }
        fmt::print(file, "\n");
    }
}

void System::process_this() {
    type_stride = total_types + 1;
    std::vector<float> atomic_radius(type_stride, 0.0f);
    type_is_X.assign(type_stride, 0);
    if (static_cast<int>(type_names.size()) < type_stride) {
        type_names.resize(type_stride);
    }

    for (const auto& [typ_s, typ_i] : type_stoi) {
        type_names[typ_i] = typ_s;
        if (typ_s == "X") type_is_X[typ_i] = 1;
        auto it = ELEMENT_ATOMIC_RADII.find(typ_s);
        atomic_radius[typ_i] = (it != ELEMENT_ATOMIC_RADII.end()) ? it->second : ELEMENT_ATOMIC_RADII.at("X");
    }

    bond_rsq_flat.assign(static_cast<std::size_t>(type_stride) * type_stride, 0.0f);
    bond_counts_flat.assign(static_cast<std::size_t>(type_stride) * type_stride, 0);

    for (int type_i = 1; type_i <= total_types; type_i++) {
        for (int type_j = 1; type_j <= total_types; type_j++) {
            float bond_radius = 0.0f;
            if (atomic_radius[type_i] != 0.0f && atomic_radius[type_j] != 0.0f) {
                bond_radius = 0.5f * (atomic_radius[type_i] + atomic_radius[type_j]) * RVDW_FACTOR;
            }
            if (bond_radius > neigh_radius) {
                neigh_radius = bond_radius;
            }
            const float rsq = bond_radius * bond_radius;
            bond_rsq_flat[type_i * type_stride + type_j] = rsq;
            bond_radius_sq[{type_i, type_j}] = rsq;
            bond_type_counts[{type_i, type_j}] = 0;
        }
    }

    search_neigh();
    build_bonds_by_radius();
    build_molecules();

    if (!FLAG_NO_RINGS) {
        compute_ring_counts();
    }
}

void System::prepare_counters() {
    prepared_species_counts.clear();
    prepared_bond_counts.clear();
    prepared_ring_counts.clear();
    prepared_atom_bonded_num_counts.clear();

    // Aggregate species by structure_id in parallel per frame
    std::unordered_map<std::uint64_t, std::size_t> seen_idx;
    seen_idx.reserve(std::min<std::size_t>(molecules.size(), 256));
    for (const Molecule* mol : molecules) {
        auto [it, inserted] = seen_idx.emplace(mol->structure_id, prepared_species_counts.size());
        if (inserted) {
            prepared_species_counts.push_back({{mol->structure_id, mol->formula, mol->smiles}, 1});
        } else {
            prepared_species_counts[it->second].count += 1;
        }
    }

    // Bonds
    for (const auto& [ij, count] : bond_type_counts) {
        const std::string& sa = type_names[ij.first];
        const std::string& sb = type_names[ij.second];
        const std::string& type_a = (sa >= sb) ? sa : sb;
        const std::string& type_b = (sa >= sb) ? sb : sa;
        std::string key = type_a + "-" + type_b;
        prepared_bond_counts[key] += static_cast<int>(count);
    }

    // Atom bonded nums (flat array instead of std::map per atom)
    int max_v_global = 0;
    for (const auto& [tid, tname] : type_itos) {
        auto it = ELEMENT_MAX_VALENCIES.find(tname);
        int mv = (it == ELEMENT_MAX_VALENCIES.end()) ? 4 : it->second;
        if (mv > max_v_global) max_v_global = mv;
    }
    const int v_stride = max_v_global + 2;
    std::vector<int> bonded_num_flat(static_cast<std::size_t>(total_types + 1) * v_stride, 0);
    for (const Atom* atom : atoms) {
        const int deg = static_cast<int>(atom->bonded_atoms.size());
        if (deg < v_stride) {
            bonded_num_flat[atom->type_id * v_stride + deg]++;
        }
    }
    for (const auto& [type_id, type_string] : type_itos) {
        auto it = ELEMENT_MAX_VALENCIES.find(type_string);
        const int mv = (it == ELEMENT_MAX_VALENCIES.end()) ? 4 : it->second;
        for (int valence = 0; valence <= mv; ++valence) {
            std::string key = type_string + "-" + std::to_string(valence);
            prepared_atom_bonded_num_counts[key] = bonded_num_flat[type_id * v_stride + valence];
        }
    }

    // Rings
    for (const auto& [ring_size, count] : ring_counts) {
        std::string key = "ring size " + std::to_string(ring_size);
        prepared_ring_counts[key] = count;
    }
}

void System::commit_counters() {
    species_counter->import_frame_species_counts(frame_id, prepared_species_counts);
    bond_counter->import_frame_values(frame_id, prepared_bond_counts);
    atom_bonded_num_counter->import_frame_values(frame_id, prepared_atom_bonded_num_counts);
    ring_counter->import_frame_values(frame_id, prepared_ring_counts);
}

void System::process_counters() {
    prepare_counters();
    std::lock_guard<std::mutex> lock(species_counter_mutex);
    commit_counters();
}

void System::compute_ring_counts() {
    for (int i = MIN_RING_SIZE; i <= MAX_RING_SIZE; i++) {
        ring_counts[i] = 0;
    }

    struct FoundRing {
        std::uint64_t mask = 0;
        int len = 0;
        int verts[16];
    };

    auto is_sorted_subset = [](const int* sub, int sub_len, const int* sup, int sup_len) -> bool {
        int i = 0, j = 0;
        while (i < sub_len && j < sup_len) {
            if (sub[i] == sup[j]) { ++i; ++j; }
            else if (sub[i] > sup[j]) { ++j; }
            else { return false; }
        }
        return i == sub_len;
    };

    const std::size_t n_total = atoms.size();
    std::vector<int> atom_to_local(n_total, -1);
    std::vector<SmallVec<int, 8>> full_adj;
    std::vector<int> deg;
    std::vector<uint8_t> alive;
    std::vector<int> peel_q;
    std::vector<int> local_to_core;
    std::vector<Atom*> core_atoms;
    std::vector<SmallVec<int, 8>> core_adj;
    std::vector<uint8_t> in_path;
    std::vector<uint8_t> adj_to_start;
    std::vector<FoundRing> found_rings;
    std::vector<FoundRing> kept_rings;
    std::vector<std::vector<int>> rings_by_v0;

    for (Molecule* molecule : molecules) {
        const int m = static_cast<int>(molecule->mol_atoms.size());
        if (m < MIN_RING_SIZE) continue;

        // Quick Euler check: a connected component with |E| < |V| is a tree (0 rings!)
        if (static_cast<int>(molecule->mol_bonds.size()) < m) continue;

        // Assign local indices 0..m-1
        for (int i = 0; i < m; ++i) {
            atom_to_local[molecule->mol_atoms[i]->index] = i;
        }

        full_adj.resize(m);
        deg.resize(m);
        alive.assign(m, 1);
        peel_q.clear();

        for (int i = 0; i < m; ++i) {
            full_adj[i].clear();
            Atom* a = molecule->mol_atoms[i];
            for (Atom* nb : a->bonded_atoms) {
                full_adj[i].push_back(atom_to_local[nb->index]);
            }
            deg[i] = static_cast<int>(full_adj[i].size());
            if (deg[i] < 2) {
                alive[i] = 0;
                peel_q.push_back(i);
            }
        }

        // 2-core peeling: iteratively remove degree < 2 vertices
        std::size_t qh = 0;
        while (qh < peel_q.size()) {
            const int u = peel_q[qh++];
            for (int v : full_adj[u]) {
                if (alive[v]) {
                    if (--deg[v] < 2) {
                        alive[v] = 0;
                        peel_q.push_back(v);
                    }
                }
            }
        }

        // Compact 2-core vertices
        local_to_core.assign(m, -1);
        core_atoms.clear();
        for (int i = 0; i < m; ++i) {
            if (alive[i]) {
                local_to_core[i] = static_cast<int>(core_atoms.size());
                core_atoms.push_back(molecule->mol_atoms[i]);
            }
        }

        const int cn = static_cast<int>(core_atoms.size());
        if (cn < MIN_RING_SIZE) continue;

        core_adj.resize(cn);
        for (int i = 0; i < m; ++i) {
            const int cu = local_to_core[i];
            if (cu < 0) continue;
            core_adj[cu].clear();
            for (int v : full_adj[i]) {
                const int cv = local_to_core[v];
                if (cv >= 0) core_adj[cu].push_back(cv);
            }
        }

        found_rings.clear();
        in_path.assign(cn, 0);
        adj_to_start.assign(cn, 0);
        int path[16];

        const int min_d = MIN_RING_SIZE - 1;
        const int max_d = MAX_RING_SIZE - 1;

        for (int s = 0; s < cn; ++s) {
            // Mark neighbors of s with index > s
            int high_deg = 0;
            for (int nb : core_adj[s]) {
                if (nb > s) {
                    adj_to_start[nb] = 1;
                    ++high_deg;
                }
            }
            if (high_deg >= 2) {
                path[0] = s;
                in_path[s] = 1;

                // Iterative DFS or lightweight recursive lambda
                auto dfs = [&](auto&& self, int u, int depth) -> void {
                    if (depth >= min_d && adj_to_start[u]) {
                        if (path[1] < u) {
                            FoundRing r;
                            r.len = depth + 1;
                            std::uint64_t mask = 0;
                            for (int k = 0; k <= depth; ++k) {
                                const int v = path[k];
                                r.verts[k] = v;
                                mask |= (1ULL << (v & 63));
                            }
                            r.mask = mask;
                            // Insertion sort small array (len <= 8)
                            for (int a = 1; a < r.len; ++a) {
                                const int key = r.verts[a];
                                int b = a - 1;
                                while (b >= 0 && r.verts[b] > key) {
                                    r.verts[b + 1] = r.verts[b];
                                    --b;
                                }
                                r.verts[b + 1] = key;
                            }
                            found_rings.push_back(r);
                        }
                        // Any longer cycle extending path[0..depth] is a strict superset of
                        // this cycle and will always be eliminated by minimal-ring filtering.
                        return;
                    }
                    if (depth >= max_d) return;

                    for (int nb : core_adj[u]) {
                        if (nb > s && !in_path[nb]) {
                            in_path[nb] = 1;
                            path[depth + 1] = nb;
                            self(self, nb, depth + 1);
                            in_path[nb] = 0;
                        }
                    }
                };

                for (int nb : core_adj[s]) {
                    if (nb > s) {
                        in_path[nb] = 1;
                        path[1] = nb;
                        dfs(dfs, nb, 1);
                        in_path[nb] = 0;
                    }
                }
                in_path[s] = 0;
            }
            for (int nb : core_adj[s]) {
                if (nb > s) adj_to_start[nb] = 0;
            }
        }

        if (found_rings.empty()) continue;

        // Sort by ring size ascending so smaller rings are accepted first
        std::sort(found_rings.begin(), found_rings.end(),
            [](const FoundRing& a, const FoundRing& b) { return a.len < b.len; });

        kept_rings.clear();
        rings_by_v0.resize(cn);
        for (int i = 0; i < cn; ++i) rings_by_v0[i].clear();

        for (const auto& cand : found_rings) {
            bool dominated = false;
            for (int k = 0; k < cand.len && !dominated; ++k) {
                const int v = cand.verts[k];
                for (int ridx : rings_by_v0[v]) {
                    const auto& kept = kept_rings[ridx];
                    if ((kept.mask & cand.mask) != kept.mask) continue;
                    if (is_sorted_subset(kept.verts, kept.len, cand.verts, cand.len)) {
                        dominated = true;
                        break;
                    }
                }
            }
            if (!dominated) {
                const int ridx = static_cast<int>(kept_rings.size());
                kept_rings.push_back(cand);
                rings_by_v0[cand.verts[0]].push_back(ridx);
            }
        }

        for (const auto& ring : kept_rings) {
            ring_counts[ring.len]++;
            for (int k = 0; k < ring.len; ++k) {
                Atom* atom = core_atoms[ring.verts[k]];
                atom->on_ring = true;
                if (atom->ringsize == 0 || ring.len < atom->ringsize) {
                    atom->ringsize = ring.len;
                }
            }
        }
    }
}

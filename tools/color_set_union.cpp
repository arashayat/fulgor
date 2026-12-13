#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>

#include "include/index.hpp"

using namespace fulgor;

/*
    Union of colour sets, one union per group of colour-set ids.

    Answers "which references does this group of unitigs occur in", for many
    groups, without the colour sets themselves ever leaving the process. The
    dump tool writes every colour set as text, which for a large index is
    hundreds of gigabytes read back only to be reduced; this reduces first.

    The index is used read-only and only through color_set(id), so no k-mer is
    looked up and the dictionary is never consulted. A non-canonical index is
    therefore as usable here as a canonical one.

    Input (-q), one group per line, whitespace separated:

        <group_id> <color_set_id> <color_set_id> ...

    Output (-o) is binary and self-describing. Each group is written with
    whichever of three encodings is smallest for it, because a group may cover
    almost no references or almost all of them and neither a list nor a bitmap
    is right for both:

        magic       8 bytes  "FULUNION"
        version     u32      1
        num_colors  u64
        num_groups  u64
      then per group:
        id_len      u32,  id_len bytes of group id
        popcount    u64   how many references the union holds
        encoding    u8    0 = sorted ids, 1 = sorted ids of the complement,
                          2 = bitmap of num_colors bits
        payload_len u64,  payload_len bytes
*/

namespace {

constexpr char MAGIC[8] = {'F', 'U', 'L', 'U', 'N', 'I', 'O', 'N'};
constexpr uint32_t FORMAT_VERSION = 1;

struct group {
    std::string id;
    std::vector<uint64_t> color_set_ids;
};

std::vector<group> read_groups(std::string const& filename, uint64_t num_color_sets) {
    std::ifstream in(filename);
    if (!in.is_open()) throw std::runtime_error("cannot open query file " + filename);
    std::vector<group> groups;
    std::string line;
    uint64_t line_number = 0;
    while (std::getline(in, line)) {
        line_number += 1;
        if (line.empty() || line[0] == '#') continue;
        std::istringstream ss(line);
        group g;
        if (!(ss >> g.id)) continue;
        uint64_t color_set_id = 0;
        while (ss >> color_set_id) {
            if (color_set_id >= num_color_sets) {
                throw std::runtime_error("line " + std::to_string(line_number) + ": color_set_id " +
                                         std::to_string(color_set_id) + " is out of range; the " +
                                         "index holds " + std::to_string(num_color_sets));
            }
            g.color_set_ids.push_back(color_set_id);
        }
        groups.push_back(std::move(g));
    }
    return groups;
}

void write_u32(std::ofstream& out, uint32_t v) {
    out.write(reinterpret_cast<char const*>(&v), sizeof(v));
}
void write_u64(std::ofstream& out, uint64_t v) {
    out.write(reinterpret_cast<char const*>(&v), sizeof(v));
}

}  // namespace

template <typename FulgorIndex>
int color_set_union(std::string const& index_filename, std::string const& query_filename,
                    std::string const& output_filename, bool verbose) {
    FulgorIndex index;
    if (verbose) essentials::logger("loading index from disk...");
    essentials::load(index, index_filename.c_str());
    if (verbose) essentials::logger("DONE");

    const uint64_t num_colors = index.num_colors();
    const uint64_t num_words = (num_colors + 63) / 64;
    const uint64_t bitmap_bytes = (num_colors + 7) / 8;

    auto groups = read_groups(query_filename, index.num_color_sets());
    if (verbose) {
        std::cerr << "read " << groups.size() << " groups over " << num_colors << " references"
                  << std::endl;
    }

    std::ofstream out(output_filename, std::ios::binary);
    if (!out.is_open()) throw std::runtime_error("cannot open output file " + output_filename);
    out.write(MAGIC, sizeof(MAGIC));
    write_u32(out, FORMAT_VERSION);
    write_u64(out, num_colors);
    write_u64(out, groups.size());

    std::vector<uint64_t> bitmap(num_words);
    std::vector<uint32_t> listed;
    essentials::timer_type t;
    t.start();

    for (auto const& g : groups) {
        std::fill(bitmap.begin(), bitmap.end(), uint64_t(0));
        for (uint64_t color_set_id : g.color_set_ids) {
            auto it = index.color_set(color_set_id);
            const uint32_t size = it.size();
            for (uint32_t j = 0; j != size; ++j) {
                const uint64_t color = it.value();
                bitmap[color >> 6] |= uint64_t(1) << (color & 63);
                it.next();
            }
        }

        uint64_t popcount = 0;
        for (uint64_t w : bitmap) popcount += __builtin_popcountll(w);

        /* smallest of: the ids, the ids it does not hold, the bits */
        const uint64_t ids_bytes = popcount * sizeof(uint32_t);
        const uint64_t complement_bytes = (num_colors - popcount) * sizeof(uint32_t);
        uint8_t encoding = 2;
        uint64_t payload_len = bitmap_bytes;
        if (ids_bytes <= complement_bytes && ids_bytes < bitmap_bytes) {
            encoding = 0;
            payload_len = ids_bytes;
        } else if (complement_bytes < ids_bytes && complement_bytes < bitmap_bytes) {
            encoding = 1;
            payload_len = complement_bytes;
        }

        write_u32(out, static_cast<uint32_t>(g.id.size()));
        out.write(g.id.data(), g.id.size());
        write_u64(out, popcount);
        out.write(reinterpret_cast<char const*>(&encoding), sizeof(encoding));
        write_u64(out, payload_len);

        if (encoding == 2) {
            out.write(reinterpret_cast<char const*>(bitmap.data()), bitmap_bytes);
        } else {
            const bool want_set = (encoding == 0);
            listed.clear();
            for (uint64_t color = 0; color != num_colors; ++color) {
                const bool present = (bitmap[color >> 6] >> (color & 63)) & 1;
                if (present == want_set) listed.push_back(static_cast<uint32_t>(color));
            }
            out.write(reinterpret_cast<char const*>(listed.data()),
                      listed.size() * sizeof(uint32_t));
        }
    }
    t.stop();
    out.close();

    if (verbose) {
        std::cerr << "united " << groups.size() << " groups in " << t.elapsed() / 1000000
                  << " sec" << std::endl;
    }
    return 0;
}

int color_set_union(int argc, char** argv) {
    cmd_line_parser::parser parser(argc, argv);
    parser.add("index_filename", "The Fulgor index filename.", "-i", true);
    parser.add("query_filename",
               "Groups of color-set ids, one group per line: <group_id> <id> <id> ...", "-q", true);
    parser.add("output_filename", "File where the unions will be written, in binary.", "-o", true);
    parser.add("verbose", "Verbose output (default is false).", "--verbose", false, true);
    if (!parser.parse()) return 1;

    auto index_filename = parser.get<std::string>("index_filename");
    auto query_filename = parser.get<std::string>("query_filename");
    auto output_filename = parser.get<std::string>("output_filename");
    bool verbose = parser.get<bool>("verbose");
    if (verbose) util::print_cmd(argc, argv);

    if (is_meta_diff(index_filename)) {
        return color_set_union<mdfur_index_t>(index_filename, query_filename, output_filename,
                                              verbose);
    } else if (is_meta(index_filename)) {
        return color_set_union<mfur_index_t>(index_filename, query_filename, output_filename,
                                             verbose);
    } else if (is_diff(index_filename)) {
        return color_set_union<dfur_index_t>(index_filename, query_filename, output_filename,
                                             verbose);
    } else if (is_hybrid(index_filename)) {
        return color_set_union<hfur_index_t>(index_filename, query_filename, output_filename,
                                             verbose);
    }

    std::cerr << "Wrong index filename supplied." << std::endl;
    return 1;
}

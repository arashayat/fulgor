#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <algorithm>

#include "include/index.hpp"

using namespace fulgor;

/*
    A fingerprint per reference, over a given set of colour sets.

    Two references that belong to exactly the same colour sets are
    interchangeable: every query that one satisfies, the other satisfies, at
    every distance. Downstream they are one row, not two. This says how many
    genuinely distinct references a set of colour sets can tell apart, which
    is what decides whether collapsing them is worth doing.

    Input (-q) is colour-set ids, whitespace separated; they are sorted, so
    the fingerprint does not depend on the order given. Output (-o) is binary:

        magic       8 bytes  "FULPROF\0"
        version     u32      1
        num_colors  u64
        then one u64 fingerprint per reference, in reference order.

    Fingerprints are 64-bit, so two references that differ could collide. At a
    few million references the chance is around one in ten million, which is
    small enough to count distinct values directly but not to treat a match as
    proof for any particular pair.
*/

namespace {

constexpr char PROFILE_MAGIC[8] = {'F', 'U', 'L', 'P', 'R', 'O', 'F', '\0'};
constexpr uint32_t PROFILE_FORMAT_VERSION = 1;
constexpr uint64_t FNV_PRIME = 1099511628211ULL;
constexpr uint64_t GOLDEN = 0x9e3779b97f4a7c15ULL;

std::vector<uint64_t> read_ids(std::string const& filename, uint64_t num_color_sets) {
    std::ifstream in(filename);
    if (!in.is_open()) throw std::runtime_error("cannot open query file " + filename);
    std::vector<uint64_t> ids;
    uint64_t id = 0;
    while (in >> id) {
        if (id >= num_color_sets) {
            throw std::runtime_error("color_set_id " + std::to_string(id) +
                                     " is out of range; the index holds " +
                                     std::to_string(num_color_sets));
        }
        ids.push_back(id);
    }
    std::sort(ids.begin(), ids.end());
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
    return ids;
}

}  // namespace

template <typename FulgorIndex>
int color_profiles(std::string const& index_filename, std::string const& query_filename,
                   std::string const& output_filename, bool verbose) {
    FulgorIndex index;
    if (verbose) essentials::logger("loading index from disk...");
    essentials::load(index, index_filename.c_str());
    if (verbose) essentials::logger("DONE");

    const uint64_t num_colors = index.num_colors();
    auto ids = read_ids(query_filename, index.num_color_sets());
    if (verbose) {
        std::cerr << "fingerprinting " << num_colors << " references over " << ids.size()
                  << " distinct color sets" << std::endl;
    }

    std::vector<uint64_t> fingerprint(num_colors, GOLDEN);
    essentials::timer_type t;
    t.start();
    for (uint64_t color_set_id : ids) {
        auto it = index.color_set(color_set_id);
        const uint32_t size = it.size();
        const uint64_t mixed = (color_set_id + GOLDEN) * FNV_PRIME;
        for (uint32_t j = 0; j != size; ++j) {
            const uint64_t color = it.value();
            fingerprint[color] = (fingerprint[color] ^ mixed) * FNV_PRIME;
            it.next();
        }
    }
    t.stop();

    std::ofstream out(output_filename, std::ios::binary);
    if (!out.is_open()) throw std::runtime_error("cannot open output file " + output_filename);
    out.write(PROFILE_MAGIC, sizeof(PROFILE_MAGIC));
    out.write(reinterpret_cast<char const*>(&PROFILE_FORMAT_VERSION), sizeof(PROFILE_FORMAT_VERSION));
    out.write(reinterpret_cast<char const*>(&num_colors), sizeof(num_colors));
    out.write(reinterpret_cast<char const*>(fingerprint.data()),
              fingerprint.size() * sizeof(uint64_t));
    out.close();

    if (verbose) {
        std::cerr << "fingerprinted in " << t.elapsed() / 1000000 << " sec" << std::endl;
    }
    return 0;
}

int color_profiles(int argc, char** argv) {
    cmd_line_parser::parser parser(argc, argv);
    parser.add("index_filename", "The Fulgor index filename.", "-i", true);
    parser.add("query_filename", "Color-set ids to fingerprint over, whitespace separated.", "-q",
               true);
    parser.add("output_filename", "File where the fingerprints will be written, in binary.", "-o",
               true);
    parser.add("verbose", "Verbose output (default is false).", "--verbose", false, true);
    if (!parser.parse()) return 1;

    auto index_filename = parser.get<std::string>("index_filename");
    auto query_filename = parser.get<std::string>("query_filename");
    auto output_filename = parser.get<std::string>("output_filename");
    bool verbose = parser.get<bool>("verbose");
    if (verbose) util::print_cmd(argc, argv);

    if (is_meta_diff(index_filename)) {
        return color_profiles<mdfur_index_t>(index_filename, query_filename, output_filename,
                                             verbose);
    } else if (is_meta(index_filename)) {
        return color_profiles<mfur_index_t>(index_filename, query_filename, output_filename,
                                            verbose);
    } else if (is_diff(index_filename)) {
        return color_profiles<dfur_index_t>(index_filename, query_filename, output_filename,
                                            verbose);
    } else if (is_hybrid(index_filename)) {
        return color_profiles<hfur_index_t>(index_filename, query_filename, output_filename,
                                            verbose);
    }

    std::cerr << "Wrong index filename supplied." << std::endl;
    return 1;
}

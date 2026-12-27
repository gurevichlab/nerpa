#include "write_matches.h"
#include "data_types.h"
#include <fstream>
#include <stdexcept>
#include "parsing/json.hpp"
#include <algorithm>

void write_output_to_json(const std::vector<MatchInfo>& matches,
                          const std::string& output_path)
{
    using json = nlohmann::json;

    json matches_json = json::array();

    std::transform(matches.begin(), matches.end(), std::back_inserter(matches_json), [](const auto& match) {
        return json{
                {"match_id", match.match_id},
                {"score", match.score},
                {"p_value", match.p_value ? json(*match.p_value) : json(nullptr)},
                {"scoring_scheme", match.scoring_scheme},
                {"bgc_variant_id", {
                                  {"bgc_id", {
                                                     {"antiSMASH_file", genome_id(bgc_id(match.bgc_variant_id))},
                                                     {"contig_idx", contig_idx(bgc_id(match.bgc_variant_id))},
                                                     {"bgc_idx", bgc_idx(bgc_id(match.bgc_variant_id))}
                                             }},
                                  {"variant_idx", variant_idx(match.bgc_variant_id)}
                          }},
                {"nrp_id", match.nrp_id},
                {"nrp_linearization", match.linearization.second},
                {"optimal_path", match.optimal_path}
        };
    });
    std::ofstream ofs(output_path);
    if (!ofs.is_open()) {
        throw std::runtime_error("Failed to open output file: " + output_path);
    }
    ofs << matches_json.dump(2) << std::endl;
}

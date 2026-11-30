#include "parse_nrps.h"
#include <fstream>
#include <stdexcept>
#include "json.hpp"
#include <iostream>

std::vector<std::pair<NRP_Linearizations, NRP_ID>>
parse_nrps_from_json(const std::string& nrp_json_path)
{
    using json = nlohmann::json;
    std::vector<std::pair<NRP_Linearizations, NRP_ID>> nrp_linearizations;

    std::ifstream ifs(nrp_json_path);
    if (!ifs.is_open()) {
        throw std::runtime_error("Failed to open NRP JSON file: " + nrp_json_path);
    }

    json j;
    ifs >> j;
    if (!j.is_array()) {
        throw std::runtime_error("NRP JSON top-level must be an array.");
    }

    for (auto& entry : j) {
        NRP_ID nrp_id = entry.at("nrp_id").get<std::string>();
        NRP_Linearizations nrp_obj;
        // Parse non_iterative
        for (auto& lin_j : entry.at("non_iterative")) {
            NRP_Linearization lin;
            auto mon_codes_j = lin_j.at(0);
            auto rban_idxs_j = lin_j.at(1);
            assert(mon_codes_j.size() == rban_idxs_j.size() and "Non-iterative: Monomer and rBAN index sequences must be of equal length.");

            for (auto& m : mon_codes_j) {
                lin.first.push_back(m.get<MonCode>());
            }

            for (auto& r : rban_idxs_j) {
                lin.second.push_back(r.get<rBAN_idx>());
            }
            nrp_obj.non_iterative.push_back(lin);
        }

        nrp_linearizations.emplace_back(std::move(nrp_obj), nrp_id);
    }
    return nrp_linearizations;
}

#include "parse_hmms.h"
#include <fstream>
#include <stdexcept>
#include "json.hpp" // https://github.com/nlohmann/json
#include <iostream>
#include <limits>

HMM parse_hmm(const nlohmann::json& entry)
{
    HMM hmm;

    // parse BGC Variant ID ID
    // std::cout << "Parsing BGC Variant ID from JSON entry." << std::endl;
    auto genome_id   = entry.at("bgc_variant_id").at("bgc_id").at("antiSMASH_file").get<std::string>();
    int contig_idx   = entry.at("bgc_variant_id").at("bgc_id").at("contig_idx").get<int>();
    int bgc_idx      = entry.at("bgc_variant_id").at("bgc_id").at("bgc_idx").get<int>();
    int variant_idx  = entry.at("bgc_variant_id").at("variant_idx").get<int>();
    BGC_ID bgc_id = std::make_tuple(genome_id, contig_idx, bgc_idx);
    BGC_Variant_ID bgc_variant_id = std::make_tuple(bgc_id, variant_idx);

    hmm.bgc_variant_id = bgc_variant_id;

    // transitions
    // std::cout << "Parsing transitions from JSON entry." << std::endl;
    for (auto& st : entry.at("transitions")) {
        std::vector<std::pair<StateIdx, LogProb>> row;
        for (auto& pair_j : st) {
            StateIdx st_to = pair_j.at(0).get<StateIdx>();
	    auto prob_val = pair_j.at(1);
	    LogProb prob;
	    if (prob_val.is_null()) {
	      // null → -∞
	      prob = -std::numeric_limits<LogProb>::infinity();
	    } else {
	      // normal finite value
	      prob = prob_val.get<LogProb>();
	    }
            row.emplace_back(st_to, prob);
        }
        hmm.transitions.push_back(row);
    }
    // emissions
    // std::cout << "Parsing emissions from JSON entry." << std::endl;
    for (auto& em_row : entry.at("emissions")) {
        std::vector<LogProb> em_vec;
        for (auto& val : em_row) {
            if (val.is_null()) {
                // null → -∞
                em_vec.push_back(-std::numeric_limits<LogProb>::infinity());
            } else {
                // normal finite value
                em_vec.push_back(val.get<LogProb>());
            }
        }
        hmm.emissions.push_back(em_vec);
    }
    // module_start_states
    // std::cout << "Parsing module start states from JSON entry." << std::endl;
    for (auto& val : entry.at("module_start_states")) {
        hmm.module_start_states.push_back(val.get<StateIdx>());
    }
    // module_match_states
    // std::cout << "Parsing module match states from JSON entry." << std::endl;
    for (auto& val : entry.at("module_match_states")) {
        hmm.module_match_states.push_back(val.get<StateIdx>());
    }

    if (entry.contains("emission_log_probs_for_p_values")) {
        for (const auto& row : entry.at("emission_log_probs_for_p_values")) {
            auto& emissions = hmm.emission_log_probs_for_p_values.emplace_back();
            for (const auto& value : row) {
                emissions.push_back(value.is_null() ? -std::numeric_limits<LogProb>::infinity()
                                                    : value.get<LogProb>());
            }
        }
        if (hmm.emission_log_probs_for_p_values.size() != hmm.emissions.size()) {
            throw std::runtime_error("P-value emissions must have one row per HMM state");
        }
    }

    if (entry.contains("edge_types")) {
        hmm.edge_types = entry.at("edge_types").get<decltype(hmm.edge_types)>();
        if (!hmm.edge_types.empty()) {
            if (hmm.edge_types.size() != hmm.transitions.size()) {
                throw std::runtime_error("Edge types must have one row per HMM state");
            }
            for (size_t state = 0; state < hmm.transitions.size(); ++state) {
                if (hmm.edge_types[state].size() != hmm.transitions[state].size()) {
                    throw std::runtime_error("Edge types must match the transition rows");
                }
            }
        }
    }
    if (entry.contains("state_types")) {
        hmm.state_types = entry.at("state_types").get<decltype(hmm.state_types)>();
    }
    if (entry.contains("state_module_idxs")) {
        for (const auto& value : entry.at("state_module_idxs")) {
            if (value.is_null()) hmm.state_module_idxs.emplace_back(std::nullopt);
            else hmm.state_module_idxs.emplace_back(value.get<int>());
        }
    }

    hmm.scoring_scheme = entry.value("scoring_scheme", std::string("LOG_PROBS"));

    return hmm;
}

std::unordered_map<BGC_Variant_ID , HMM>
parse_hmms_from_json(const std::string& hmm_json_path)
{
    using json = nlohmann::json;
    std::unordered_map<BGC_Variant_ID, HMM> hmms_for_matching;

    std::ifstream ifs(hmm_json_path);
    if (!ifs.is_open()) {
        throw std::runtime_error("Failed to open HMM JSON file: " + hmm_json_path);
    }

    json j;
    ifs >> j;
    if (!j.is_array()) {
        throw std::runtime_error("HMM JSON top-level must be an array.");
    }

    for (auto& hmm_info : j) {
        auto hmm = parse_hmm(hmm_info);
        auto bgc_variant_id = hmm.bgc_variant_id;
        hmms_for_matching[bgc_variant_id] = std::move(hmm);
    }

    return hmms_for_matching;
}

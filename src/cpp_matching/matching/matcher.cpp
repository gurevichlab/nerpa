#include "../data_types.h"
#include "matcher.h"
#include "viterbi_algorithm.h"
#include "../openmp_wrapper.h"
#include <vector>
#include <limits>
#include <utility>
#include <cassert>
#include <cmath>
#include <algorithm>
#include <iostream>
using namespace std;

bool floats_are_close(double a, double b, double rel_eps = 1e-3, double abs_eps = 1e-3) {
  bool result = std::fabs(a - b) <= std::max(abs_eps, rel_eps * std::max(std::fabs(a), std::fabs(b)));
  if (!result) {
    std::cerr << "Warning: Values " << a << " and " << b << " are not close." << std::endl;
  }
  return result;
}

std::pair<LogProb, const NRP_Linearization*>
get_best_linearization_for_nrp(const HMM& hmm,
                               const NRP_Linearizations& nrp_linearizations)
{
    LogProb best_score = -std::numeric_limits<LogProb>::infinity();
    const NRP_Linearization* best_linearization = nullptr;

    for (const auto& linearization : nrp_linearizations.non_iterative) {
        LogProb score = get_hmm_score(hmm, linearization.first);
        if (score > best_score) {
            best_score = score;
            best_linearization = &linearization;
        }
    }

    return {best_score, best_linearization};
}

vector<MatchInfoLight>
get_best_matches_for_bgc_variant(const HMM& hmm,
                                 const BGC_Variant_ID & bgc_info,
                                 const vector<pair<NRP_Linearizations, NRP_ID>>& all_nrp_linearizations,
                                 const int max_num_matches_per_bgc)
{
    vector<MatchInfoLight> best_matches;
    for (const auto& [nrp_linearizations, nrp_id] : all_nrp_linearizations) {
        auto [score, linearization] = get_best_linearization_for_nrp(hmm, nrp_linearizations);
        if (!linearization) continue;

        best_matches.push_back({score, hmm.scoring_scheme, bgc_info, nrp_id, linearization});
    }

    sort(best_matches.begin(), best_matches.end(),
         [](const auto& a, const auto& b) {
             return a.score > b.score;
         });

    // Truncate to at most max_num_matches_per_bgc entries.
    if (best_matches.size() > static_cast<size_t>(max_num_matches_per_bgc) and max_num_matches_per_bgc > 0) {
        best_matches.resize(max_num_matches_per_bgc);
    }
    return best_matches;
}

vector<MatchInfoLight>
get_best_matches_for_nrp(const NRP_ID& nrp_id,
                         const NRP_Linearizations& nrp_linearization,
                         const vector<pair<BGC_Variant_ID, HMM>>& hmms,
                         const int max_num_matches_per_nrp)
{

    vector<MatchInfoLight> best_matches;
    for (const auto& [bgc_info, hmm] : hmms) {
        auto [score, linearization] = get_best_linearization_for_nrp(hmm, nrp_linearization);
        if (!linearization) continue;

        best_matches.push_back({score, hmm.scoring_scheme, bgc_info, nrp_id, linearization});
    }

    sort(best_matches.begin(), best_matches.end(),
         [](const auto& a, const auto& b) {
             return a.score > b.score;
         });

    // Truncate to at most max_num_matches_per_bgc entries.
    if (best_matches.size() > static_cast<size_t>(max_num_matches_per_nrp) and max_num_matches_per_nrp > 0) {
        best_matches.resize(max_num_matches_per_nrp);
    }
    return best_matches;
}


vector<MatchInfoLight> filter_and_sort_matches(const vector<MatchInfoLight>& matches,
                                               const MatchingConfig& config)
{
    {
        // Step 0: For each NRP, keep only the top variant per BGC
        unordered_map<NRP_ID, unordered_map<BGC_ID, MatchInfoLight>> unique_matches_map;
        for (const auto& match : matches) {
            // Normalize the BGC key by setting its variant_idx to 0.
            BGC_ID _bgc_id = bgc_id(match.bgc_variant_id);

            // Insert or update the best match for this (nrp_id, bgc_id) pair.
            auto& bgc_map = unique_matches_map[match.nrp_id];
            auto it = bgc_map.find(_bgc_id);
            if (it == bgc_map.end() or match.score > it->second.score) {
                bgc_map[_bgc_id] = match;
            }
        }

        // Collect the unique matches.
        vector<MatchInfoLight> unique_matches;
        for (const auto& nrp_pair : unique_matches_map) {
            for (const auto& bgc_pair : nrp_pair.second) {
                unique_matches.push_back(bgc_pair.second);
            }
        }

        // Step 1: Sort all matches by descending score.
        vector<MatchInfoLight> sortedMatches = std::move(unique_matches);
        sort(sortedMatches.begin(), sortedMatches.end(),
             [](const MatchInfoLight& a, const MatchInfoLight& b) {
            return a.score > b.score;
        });

        // Step 2: Filter by BGC. For each BGC (ignoring variant_idx), only keep up to max_num_matches_per_bgc.
        // Define BGC_key as a tuple of (genome_id, contig_idx, bgc_idx).
        unordered_map<BGC_ID, int> bgcCounts;
        unordered_map<NRP_ID, int> nrpCounts;
        vector<MatchInfoLight> top_matches;
        for (const auto& match : sortedMatches) {
            BGC_ID _bgc_id = bgc_id(match.bgc_variant_id);
            NRP_ID nrp_id = match.nrp_id;

            bool can_add_for_bgc = (bgcCounts[_bgc_id] < config.max_num_matches_per_bgc or config.max_num_matches_per_bgc == 0);
            bool can_add_for_nrp = (nrpCounts[nrp_id] < config.max_num_matches_per_nrp or config.max_num_matches_per_nrp == 0);
            bool should_add_for_bgc = bgcCounts[_bgc_id] < config.min_num_matches_per_bgc;
            bool should_add_for_nrp = nrpCounts[nrp_id] < config.min_num_matches_per_nrp;
            if ((can_add_for_bgc and can_add_for_nrp) or should_add_for_bgc or should_add_for_nrp) {
                top_matches.push_back(match);
                bgcCounts[_bgc_id]++;
                nrpCounts[nrp_id]++;
            }
        }

        // Step 3: From the remaining matches, return only the top max_num_matches overall.
        if (top_matches.size() > static_cast<size_t>(config.max_num_matches) and config.max_num_matches > 0) {
            top_matches.resize(config.max_num_matches);
        }

        return top_matches;
    }
}

MatchInfo get_full_match_info(int match_id,
                              const MatchInfoLight& match_light,
                              const HMM& hmm)
{
    const auto& linearization = *match_light.linearization;
    auto [path_score, optimal_path] = get_opt_hmm_path(
        hmm, 0, static_cast<StateIdx>(hmm.transitions.size() - 1), linearization.first);
    assert(floats_are_close(match_light.score, path_score));

    return {match_id, match_light.score, match_light.scoring_scheme, match_light.bgc_variant_id,
            match_light.nrp_id, linearization, std::move(optimal_path)};
}

vector<MatchInfo> get_matches(const unordered_map<BGC_Variant_ID , HMM>& hmms,
                              const vector<pair<NRP_Linearizations, NRP_ID>>& nrp_linearizations,
                              const MatchingConfig& config,
                              int num_threads)
{
    // Set the number of threads for OpenMP.
    omp_set_num_threads(num_threads);

    // Convert the unordered_map into a vector for easy index-based iteration.
    vector<pair<BGC_Variant_ID , HMM>> bgc_hmm_pairs(hmms.begin(), hmms.end());

    // This vector will accumulate MatchInfoLight objects from each BGC variant.
    vector<MatchInfoLight> matches_light;

    // Parallelize processing of each BGC variant using OpenMP.
#pragma omp parallel
    {
        // Each thread collects its local matches.
        vector<MatchInfoLight> local_matches;
#pragma omp for nowait
        for (int i = 0; i < static_cast<int>(bgc_hmm_pairs.size()); i++) {
            const auto& [bgc_info, hmm] = bgc_hmm_pairs[i];
            auto matches_light_for_bgc_variant = get_best_matches_for_bgc_variant(hmm, bgc_info,
                                                                                  nrp_linearizations,
                                                                                  config.max_num_matches_per_bgc);
            local_matches.insert(local_matches.end(),
                                 matches_light_for_bgc_variant.begin(),
                                 matches_light_for_bgc_variant.end());
        }

#pragma omp for nowait
        for (int i = 0; i < static_cast<int>(nrp_linearizations.size()); i++) {
            const auto& [nrp_linearization, nrp_id] = nrp_linearizations[i];
            auto matches_light_for_nrp = get_best_matches_for_nrp(nrp_id,
                                                                  nrp_linearization,
                                                                  bgc_hmm_pairs,
                                                                  config.max_num_matches_per_nrp);
            local_matches.insert(local_matches.end(),
                                 matches_light_for_nrp.begin(),
                                 matches_light_for_nrp.end());
        }
        // Merge the thread-local matches into the global vector.
#pragma omp critical
        {
            matches_light.insert(matches_light.end(), local_matches.begin(), local_matches.end());
        }
    }

    // Filter and sort the matches according to configuration limits.
    vector<MatchInfoLight> matches_light_filtered = filter_and_sort_matches(matches_light, config);

    // Reconstruct the full match info for each filtered match.
    // Match IDs are assigned here, in the final (score-sorted) order.
    vector<MatchInfo> matches;
    for (int match_id = 0; match_id < static_cast<int>(matches_light_filtered.size()); match_id++) {
        const auto& match_light = matches_light_filtered[match_id];
        matches.push_back(get_full_match_info(match_id, match_light, hmms.at(match_light.bgc_variant_id)));
    }
    return matches;
}

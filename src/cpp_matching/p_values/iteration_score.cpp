#include "p_values/iteration_score.h"

#include <algorithm>
#include <stdexcept>

LogProb average_module_scores(const HMM& hmm, const MatchInfo& match) {
    const auto num_states = hmm.transitions.size();
    if (hmm.edge_types.size() != num_states || hmm.state_types.size() != num_states ||
        hmm.state_module_idxs.size() != num_states) {
        throw std::runtime_error("--average-iterations needs alignment metadata; regenerate the HMM JSON");
    }

    struct Contribution {
        LogProb sum = 0.0;
        size_t count = 0;
    };
    const int num_modules = static_cast<int>(hmm.module_match_states.size());
    std::vector<Contribution> modules(num_modules);
    const auto module_at = [&](StateIdx state) {
        const auto index = hmm.state_module_idxs.at(state);
        if (!index || *index < 0 || *index >= num_modules) {
            throw std::runtime_error("Missing or invalid HMM module index in alignment");
        }
        return *index;
    };
    const auto add_step = [&](int module, LogProb score) {
        modules[module].sum += score;
        ++modules[module].count;
    };

    // Mirror hmm_path_to_alignment: walk edges and consume emissions at their destinations.
    const auto& path = match.optimal_path;
    const auto& monomers = match.linearization.first;
    size_t monomer_idx = 0;
    for (size_t i = 1; i < path.size(); ++i) {
        const auto from = path[i - 1];
        const auto to = path[i];
        const auto& edges = hmm.transitions.at(from);
        const auto edge = std::find_if(edges.begin(), edges.end(),
                                       [to](const auto& entry) { return entry.first == to; });
        if (edge == edges.end()) throw std::runtime_error("Missing transition in alignment path");
        const auto& edge_type = hmm.edge_types.at(from).at(edge - edges.begin());
        const auto& state_type = hmm.state_types.at(to);
        if (edge_type == "SKIP_UNTIL_NEXT_TENTATIVE_ASSEMBLY_LINE_START" ||
            edge_type == "SKIP_MODULES_AT_END") {
            const auto first = module_at(from);
            const auto end = state_type == "CHOOSE_IF_ITERATE_BGC" ? num_modules : module_at(to);
            if (end <= first) throw std::runtime_error("Invalid module skip range in alignment");
            // Python displays the full score on every row; split it here to preserve the total.
            const auto share = edge->second / (end - first);
            for (int module = first; module < end; ++module) add_step(module, share);
            continue;
        }

        const auto& emissions = hmm.emissions.at(to);
        auto score = edge->second;
        if (!emissions.empty()) score += emissions.at(monomers.at(monomer_idx++));
        if (state_type == "MATCH" || state_type == "MATCH_POSSIBLE_ASSEMBLY_FINISH" ||
            state_type == "MATCH_LAST_MODULE") {
            add_step(module_at(to), score);
        } else if (edge_type == "SKIP_MODULE") {
            add_step(module_at(from), score);
        }
    }
    if (monomer_idx != monomers.size()) throw std::runtime_error("Unused monomers in alignment path");

    // Replace only repeated modules' sums. Other edges keep their original contribution,
    // and a path with no repeats returns the exact raw score (no floating-point drift).
    auto normalized = match.score;
    for (const auto& [sum, count] : modules) {
        if (count > 1) normalized += sum / count - sum;
    }
    return normalized;
}

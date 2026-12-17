#include "p_values/p_values.h"
#include "p_values/iteration_score.h"

#include <cmath>
#include <stdexcept>

namespace {
void expect_p_value(const MatchInfo& match, double expected) {
    if (!match.p_value || std::abs(*match.p_value - expected) > 1e-11) {
        throw std::runtime_error("Unexpected p-value");
    }
}
void test_iteration_score();
}

int main() {
    test_iteration_score();
    // The two outcomes scoring 7 tie. Neither the backward edge nor the
    // insertion self-loop belongs to the forward-only reference model.
    HMM hmm{};
    hmm.transitions = {{{1, 0}}, {{1, -0.7}, {2, 0}}, {{0, -1}, {3, 0}}, {}};
    hmm.emissions = {{}, {7, 7, 0}, {}, {}};
    hmm.emission_log_probs_for_p_values = {{}, {std::log(0.2), std::log(0.3), std::log(0.5)}, {}, {}};

    HMM legacy{};
    legacy.bgc_variant_id = {{"legacy", 0, 0}, 0};
    std::vector<MatchInfo> matches(4);
    matches[0].score = 0;
    matches[1].score = 7;
    matches[2].score = 7.05;
    matches[3].bgc_variant_id = legacy.bgc_variant_id;
    estimate_p_values(matches, {{hmm.bgc_variant_id, hmm}, {legacy.bgc_variant_id, legacy}}, 2);
    expect_p_value(matches[0], 1);
    expect_p_value(matches[1], 0.5);
    expect_p_value(matches[2], 0);
    if (matches[3].p_value) throw std::runtime_error("Legacy input unexpectedly had a p-value");

    hmm.edge_types = {{"MATCH"}, {"INSERT", "NO_INSERTIONS"}, {"ITERATE_BGC", "NO_ITERATION"}, {}};
    hmm.state_types = {"MODULE_SUBGRAPH_ROOT", "MATCH", "CHOOSE_IF_ITERATE_BGC", "FINAL"};
    hmm.state_module_idxs = {0, 0, std::nullopt, std::nullopt};
    hmm.module_match_states = {1};
    matches.resize(2);
    matches[0].score = 13;
    matches[0].optimal_path = {0, 1, 2, 0, 1, 2, 3};
    matches[0].linearization.first = {0, 1};
    matches[1].optimal_path = {0, 1, 2, 3};
    matches[1].linearization.first = {0};
    estimate_p_values(matches, {{hmm.bgc_variant_id, hmm}}, 2);
    expect_p_value(matches[0], 0);
    estimate_p_values(matches, {{hmm.bgc_variant_id, hmm}}, 2, true);
    expect_p_value(matches[0], 0.5);  // normalized score of 6
    expect_p_value(matches[1], 0.5);  // original score of 7
    if (matches[0].score != 13) throw std::runtime_error("Raw score was modified");
}

namespace {
void test_iteration_score() {
    HMM hmm{};
    hmm.transitions = {{{1, -1}, {3, -1}}, {{2, -1}, {3, 0}}, {{3, 0}},
                       {{4, 0}, {6, -6}}, {{5, 0}}, {{6, 0}}, {{0, -2}, {7, 0}}, {}};
    hmm.edge_types = {{"MATCH", "SKIP_MODULE"}, {"START_INSERTING", "NO_INSERTIONS"},
                      {"FINISH_INSERTING"}, {"MATCH", "SKIP_MODULES_AT_END"},
                      {"MATCH"}, {"FINISH_MATCHING"}, {"ITERATE_BGC", "NO_ITERATION"}, {}};
    hmm.state_types = {"MODULE_SUBGRAPH_ROOT", "MATCH", "INSERT", "MODULE_SUBGRAPH_ROOT",
                       "MATCH_POSSIBLE_ASSEMBLY_FINISH", "MATCH_LAST_MODULE", "CHOOSE_IF_ITERATE_BGC", "FINAL"};
    hmm.state_module_idxs = {0, 0, 0, 1, 1, 2, std::nullopt, std::nullopt};
    hmm.module_match_states = {1, 4, 5};
    hmm.emissions = {{}, {6}, {0, 1}, {}, {0, 0, 5}, {0, 0, 0, 7}, {}, {}};

    MatchInfo match{};
    match.score = 7;
    match.optimal_path = {0, 1, 2, 3, 6, 0, 3, 4, 5, 6, 7};
    match.linearization.first = {0, 0, 2, 3};
    // Means: (5-1)/2, (-3+5)/2, (-3+7)/2. Insertion and iteration still cost -3.
    if (average_module_scores(hmm, match) != 2) {
        throw std::runtime_error("Expected matches and skips to be averaged together");
    }

    match.score = -2;
    match.optimal_path = {0, 1, 2, 3, 6, 7};
    match.linearization.first = {0, 0};
    if (average_module_scores(hmm, match) != match.score) {
        throw std::runtime_error("A non-iterating score must not change");
    }
}
}

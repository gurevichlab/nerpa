#include "p_values/p_values.h"

#include <cmath>
#include <stdexcept>

namespace {
void expect_p_value(const MatchInfo& match, double expected) {
    if (!match.p_value || std::abs(*match.p_value - expected) > 1e-11) {
        throw std::runtime_error("Unexpected p-value");
    }
}
}

int main() {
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
}

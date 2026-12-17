#include <algorithm>
#include <cmath>
#include <exception>
#include <stdexcept>
#include "p_values/p_values.h"
#include "p_values/iteration_score.h"

using namespace std;

using DiscreteLogOdds = int;
using LogOdds = double;
using Prob = double;

const DiscreteLogOdds MIN_DISCRETE_LOG_ODDS = 0;
const DiscreteLogOdds MAX_DISCRETE_LOG_ODDS = 50000;
const LogProb LOG_ODDS_MIN_VALUE = -20.0;
const LogProb LOG_ODDS_MAX_VALUE = 50.0;

DiscreteLogOdds to_discrete_log_odds(LogOdds log_odds) {
    if (log_odds < LOG_ODDS_MIN_VALUE) {
        return MIN_DISCRETE_LOG_ODDS;
    }
    if (log_odds > LOG_ODDS_MAX_VALUE) {
        return MAX_DISCRETE_LOG_ODDS;
    }

    return static_cast<DiscreteLogOdds>(round(
            MIN_DISCRETE_LOG_ODDS + (log_odds - LOG_ODDS_MIN_VALUE) /
                                    (LOG_ODDS_MAX_VALUE - LOG_ODDS_MIN_VALUE) * (MAX_DISCRETE_LOG_ODDS - MIN_DISCRETE_LOG_ODDS)
    ));
}

LogOdds to_log_odds(DiscreteLogOdds disc_log_odds) {
    if (disc_log_odds == MIN_DISCRETE_LOG_ODDS) {
        return -INFINITY;
    } else {
        return LOG_ODDS_MIN_VALUE +
               (static_cast<double>(disc_log_odds - MIN_DISCRETE_LOG_ODDS) / (MAX_DISCRETE_LOG_ODDS - MIN_DISCRETE_LOG_ODDS)) *
               (LOG_ODDS_MAX_VALUE - LOG_ODDS_MIN_VALUE);
    }
}

vector<double> compute_hmm_p_values(const HMM& hmm) {
    const auto& emission_log_probs = hmm.emission_log_probs_for_p_values;
    int num_states = hmm.transitions.size();
    int initial_state = 0;
    int final_state = num_states - 1;

    // Normalize sampling weights after excluding iteration and insertion self-loops.
    vector<double> transition_totals(num_states, 0.0);
    vector<vector<Prob>> emission_probs(num_states);
    for (int state = 0; state < num_states; ++state) {
        for (const auto& [next_state, score] : hmm.transitions[state]) {
            if (next_state > state) transition_totals[state] += exp(score);
        }
        const auto& row = emission_log_probs[state];
        if (row.size() != hmm.emissions[state].size()) {
            throw runtime_error("Mismatched emission row for p-value estimation");
        }
        double emission_total = 0.0;
        for (const auto lp : row) {
            emission_total += emission_probs[state].emplace_back(exp(lp));
        }
        if (emission_total > 0) {
            for (auto& probability : emission_probs[state]) probability /= emission_total;
        }
    }

    vector<vector<Prob>> dp(num_states, vector<Prob>(MAX_DISCRETE_LOG_ODDS + 1, 0));
    dp[initial_state][to_discrete_log_odds(0.0)] = 1.0;

    for (int state = 0; state < num_states; ++state) {
        if (transition_totals[state] == 0) continue;
        for (int disc_log_odds = MAX_DISCRETE_LOG_ODDS; disc_log_odds > MIN_DISCRETE_LOG_ODDS; --disc_log_odds) {
            if (dp[state][disc_log_odds] == 0.0) continue;

            Prob current_prob = dp[state][disc_log_odds];
            LogOdds current_lo = to_log_odds(disc_log_odds);

            for (const auto& [next_state, transition_lo] : hmm.transitions[state]) {
                if (next_state <= state || transition_lo == -INFINITY) continue;
                const Prob transition_mass = current_prob * exp(transition_lo) / transition_totals[state];
                if (!emission_probs[next_state].empty()) {
                    for (size_t emission_idx = 0; emission_idx < emission_probs[next_state].size(); ++emission_idx) {
                        const Prob emission_prob = emission_probs[next_state][emission_idx];
                        if (emission_prob == 0) continue;
                        LogOdds emission_lo = hmm.emissions[next_state][emission_idx];

                        LogOdds new_lo = current_lo + transition_lo + emission_lo;
                        DiscreteLogOdds disc_new_lo = to_discrete_log_odds(new_lo);
                        dp[next_state][disc_new_lo] += transition_mass * emission_prob;
                    }
                } else {
                    LogOdds new_lo = current_lo + transition_lo;
                    DiscreteLogOdds disc_new_lo = to_discrete_log_odds(new_lo);
                    dp[next_state][disc_new_lo] += transition_mass;
                }
            }
        }
    }

    vector<Prob> p_values(MAX_DISCRETE_LOG_ODDS - MIN_DISCRETE_LOG_ODDS + 1, 0.0);

    p_values[MAX_DISCRETE_LOG_ODDS] = dp[final_state][MAX_DISCRETE_LOG_ODDS];

    for (int disc_log_odds = MAX_DISCRETE_LOG_ODDS - 1; disc_log_odds >= MIN_DISCRETE_LOG_ODDS; --disc_log_odds) {
        p_values[disc_log_odds] = p_values[disc_log_odds + 1] + dp[final_state][disc_log_odds];
    }

    for (double& val : p_values) {
        val = min(max(val, 0.0), 1.0);
    }

    return p_values;
}

void estimate_p_values(vector<MatchInfo>& matches,
                       const unordered_map<BGC_Variant_ID, HMM>& hmms,
                       int num_threads,
                       bool average_iterations) {
    unordered_map<BGC_Variant_ID, vector<MatchInfo*>> by_variant;
    for (auto& match : matches) {
        if (!hmms.at(match.bgc_variant_id).emission_log_probs_for_p_values.empty()) {
            by_variant[match.bgc_variant_id].push_back(&match);
        }
    }
    using Group = pair<const HMM*, const vector<MatchInfo*>*>;
    vector<Group> groups;
    for (const auto& [id, group] : by_variant) groups.emplace_back(&hmms.at(id), &group);

    exception_ptr error;
#pragma omp parallel for num_threads(num_threads) schedule(dynamic)
    for (size_t i = 0; i < groups.size(); ++i) {
        try {
            const auto& [hmm, group] = groups[i];
            const auto p_values = compute_hmm_p_values(*hmm);
            for (auto* match : *group) {
                const auto score = average_iterations ? average_module_scores(*hmm, *match) : match->score;
                match->p_value = p_values[to_discrete_log_odds(score)];
            }
        } catch (...) {
#pragma omp critical
            {
                if (!error) error = current_exception();
            }
        }
    }
    if (error) rethrow_exception(error);
}

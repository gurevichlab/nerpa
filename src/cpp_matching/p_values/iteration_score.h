#pragma once

#include "data_types.h"

// Rescore the retained alignment without changing the Viterbi score or path.
LogProb average_module_scores(const HMM& hmm, const MatchInfo& match);

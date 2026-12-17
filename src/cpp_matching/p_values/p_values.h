#pragma once

#include <unordered_map>
#include "data_types.h"

void estimate_p_values(std::vector<MatchInfo>& matches,
                       const std::unordered_map<BGC_Variant_ID, HMM>& hmms,
                       int num_threads,
                       bool average_iterations = false);

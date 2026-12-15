/*
 *  Copyright (c) 2026 The WebM project authors. All Rights Reserved.
 *
 *  Use of this source code is governed by a BSD-style license
 *  that can be found in the LICENSE file in the root of the source
 *  tree. An additional intellectual property rights grant can be found
 *  in the file PATENTS.  All contributing project authors may
 *  be found in the AUTHORS file in the root of the source tree.
 */

#include <cstdint>

#include "gtest/gtest.h"
#include "vp9/common/vp9_entropy.h"
#include "vp9/encoder/vp9_block.h"
#include "vp9/encoder/vp9_cost.h"
#include "vp9/encoder/vp9_tokenize.h"

namespace {

static_assert(ENTROPY_TOKENS <= VP9_TOKEN_COST_STRIDE,
              "ENTROPY_TOKENS exceeds padded row stride");
static_assert(sizeof(vp9_coeff_cost) * TX_SIZES == 36864,
              "token_costs size mismatch for padded uint16_t layout");

TEST(VP9Tokenize, Vp9GetTokenInBounds) {
  EXPECT_LE(EOB_TOKEN, MAX_TOKEN);
  for (int i = -CAT6_MIN_VAL; i <= CAT6_MIN_VAL; ++i) {
    auto v = vp9_get_token(i);
    EXPECT_LE(v, MAX_TOKEN) << "vp9_get_token(" << i << ")";
    EXPECT_GE(v, 0) << "vp9_get_token(" << i << ")";
  }
}

TEST(VP9Tokenize, TokenCostsFitInUint16) {
  // Worst-case vp9_coef_tree depth is 7 bits and max vp9_prob_cost is 4096,
  // giving a strict upper bound of 7 * 4096 = 28672 <= UINT16_MAX (65535).
  constexpr int kMaxTreeCost = 7 * 4096;
  static_assert(kMaxTreeCost <= UINT16_MAX, "max token cost exceeds uint16_t");

  const vpx_prob extreme_probs[2][ENTROPY_NODES] = {
    { 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1 },
    { 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255 },
  };
  for (const auto &probs : extreme_probs) {
    int costs[ENTROPY_TOKENS];
    vp9_cost_tokens(costs, probs, vp9_coef_tree);
    for (int t = 0; t < ENTROPY_TOKENS; ++t) {
      EXPECT_GE(costs[t], 0);
      EXPECT_LE(costs[t], kMaxTreeCost);
    }
    vp9_cost_tokens_skip(costs, probs, vp9_coef_tree);
    for (int t = 0; t < ENTROPY_TOKENS; ++t) {
      EXPECT_GE(costs[t], 0);
      EXPECT_LE(costs[t], kMaxTreeCost);
    }
  }

  const vpx_prob kExtremeProbs[] = { 1, 255 };
  for (int pivot = 1; pivot <= COEFF_PROB_MODELS; ++pivot) {
    for (const vpx_prob p0 : kExtremeProbs) {
      const vpx_prob model[UNCONSTRAINED_NODES] = {
        p0, p0, static_cast<vpx_prob>(pivot)
      };
      vpx_prob full[ENTROPY_NODES];
      vp9_model_to_full_probs(model, full);
      int costs[ENTROPY_TOKENS];
      int skip_costs[ENTROPY_TOKENS];
      vp9_cost_tokens(costs, full, vp9_coef_tree);
      vp9_cost_tokens_skip(skip_costs, full, vp9_coef_tree);
      EXPECT_EQ(costs[EOB_TOKEN], skip_costs[EOB_TOKEN]);
      for (int t = 0; t < ENTROPY_TOKENS; ++t) {
        EXPECT_GE(costs[t], 0);
        EXPECT_LE(costs[t], kMaxTreeCost);
        EXPECT_GE(skip_costs[t], 0);
        EXPECT_LE(skip_costs[t], kMaxTreeCost);
      }
    }
  }
}

}  // namespace

/*
 *  Copyright (c) 2026 The WebM project authors. All Rights Reserved.
 *
 *  Use of this source code is governed by a BSD-style license
 *  that can be found in the LICENSE file in the root of the source
 *  tree. An additional intellectual property rights grant can be found
 *  in the file PATENTS.  All contributing project authors may
 *  be found in the AUTHORS file in the root of the source tree.
 */

#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <memory>

#include "gtest/gtest.h"

#include "./vp9_rtcd.h"
#include "vp9/common/vp9_entropymv.h"
#include "vp9/encoder/vp9_encoder.h"
#include "vp9/encoder/vp9_mcomp.h"
#include "vpx_config.h"

namespace {

struct MockSadState {
  static constexpr int kPreStride = 512;
  static constexpr int kPreRows = 512;
  static constexpr int kCenter = 256;
  static constexpr int kOrigin = kCenter * kPreStride + kCenter;
  uint8_t src_buf[16];
  uint8_t pre_buf[kPreRows * kPreStride];
  uint8_t *origin_ptr;
  unsigned int grid[kPreRows][kPreStride];
  int sdx4df_calls;
};

MockSadState *g_mock_sad = nullptr;

unsigned int LookupMockSad(const uint8_t *ref) {
  if (g_mock_sad == nullptr) {
    ADD_FAILURE() << "g_mock_sad is null";
    return 0u;
  }
  const std::ptrdiff_t off = ref - g_mock_sad->pre_buf;
  if (off < 0 || off >= MockSadState::kPreRows * MockSadState::kPreStride) {
    ADD_FAILURE() << "Out-of-bounds SAD lookup: off=" << off;
    return 0u;
  }
  const int r = static_cast<int>(off / MockSadState::kPreStride);
  const int c = static_cast<int>(off % MockSadState::kPreStride);
  return g_mock_sad->grid[r][c];
}

unsigned int MockSdf(const uint8_t *src, int src_stride, const uint8_t *ref,
                     int ref_stride) {
  (void)src;
  (void)src_stride;
  (void)ref_stride;
  return LookupMockSad(ref);
}

void MockSdx4df(const uint8_t *src, int src_stride,
                const uint8_t *const ref_array[4], int ref_stride,
                unsigned int sad_array[4]) {
  (void)src;
  (void)src_stride;
  (void)ref_stride;
  if (g_mock_sad != nullptr) ++g_mock_sad->sdx4df_calls;
  for (int i = 0; i < 4; ++i) {
    sad_array[i] = LookupMockSad(ref_array[i]);
  }
}

struct MockMbFixture {
  MockSadState sad;
  MACROBLOCK x;
  int cost_r[2 * MV_MAX];
  int cost_c[2 * MV_MAX];
  search_site_config cfg;
  vp9_sad_fn_ptr_t fns;

  MockMbFixture() {
    std::memset(&sad, 0, sizeof(sad));
    std::memset(&x, 0, sizeof(x));
    for (auto &row : sad.grid) {
      for (unsigned int &cell : row) cell = 10000u;
    }
    sad.origin_ptr = &sad.pre_buf[MockSadState::kOrigin];
    x.plane[0].src.buf = sad.src_buf;
    x.plane[0].src.stride = 16;
    x.e_mbd.plane[0].pre[0].buf = sad.origin_ptr;
    x.e_mbd.plane[0].pre[0].stride = MockSadState::kPreStride;
    SetMvLimits(-160, 160, -160, 160);
    x.nmvjointsadcost[0] = 600;
    x.nmvjointsadcost[1] = 300;
    x.nmvjointsadcost[2] = 300;
    x.nmvjointsadcost[3] = 300;
    for (int i = 0; i < 2 * MV_MAX; ++i) {
      const int d = i - MV_MAX;
      cost_r[i] = d == 0 ? 0 : 128 + std::abs(d) * 32;
      cost_c[i] = d == 0 ? 0 : 128 + std::abs(d) * 32;
    }
    x.nmvsadcost[0] = &cost_r[MV_MAX];
    x.nmvsadcost[1] = &cost_c[MV_MAX];
    vp9_init_dsmotion_compensation(&cfg, MockSadState::kPreStride);
    fns.sdf = MockSdf;
    fns.sdx4df = MockSdx4df;
    g_mock_sad = &sad;
  }

  ~MockMbFixture() {
    if (g_mock_sad == &sad) g_mock_sad = nullptr;
  }

  void SetMvLimits(int col_min, int col_max, int row_min, int row_max) {
    x.mv_limits.col_min = col_min;
    x.mv_limits.col_max = col_max;
    x.mv_limits.row_min = row_min;
    x.mv_limits.row_max = row_max;
  }

  void SetGridSad(int mv_row, int mv_col, unsigned int val) {
    sad.grid[MockSadState::kCenter + mv_row][MockSadState::kCenter + mv_col] =
        val;
  }
};

// Pre-CL reference implementations verifying exact tie-breaking parity.
int ReferenceDiamondSearchSad(const MACROBLOCK *x,
                              const search_site_config *cfg, MV *ref_mv,
                              uint32_t start_mv_sad, MV *best_mv,
                              int search_param, int sad_per_bit, int *num00,
                              const vp9_sad_fn_ptr_t *sad_fn_ptr,
                              const MV *center_mv) {
  const MACROBLOCKD *const xd = &x->e_mbd;
  const uint8_t *what = x->plane[0].src.buf;
  const int what_stride = x->plane[0].src.stride;
  const int in_what_stride = xd->plane[0].pre[0].stride;
  const uint8_t *in_what =
      xd->plane[0].pre[0].buf + ref_mv->row * in_what_stride + ref_mv->col;
  const uint8_t *best_address = in_what;
  unsigned int bestsad = start_mv_sad;
  int best_site = -1;
  int last_site = -1;
  const MV *ss_mv = &cfg->ss_mv[search_param * cfg->searches_per_step];
  const intptr_t *ss_os = &cfg->ss_os[search_param * cfg->searches_per_step];
  const int tot_steps = cfg->total_steps - search_param;
  const MV fcenter_mv = { static_cast<int16_t>(center_mv->row >> 3),
                          static_cast<int16_t>(center_mv->col >> 3) };
  *num00 = 0;
  *best_mv = *ref_mv;
  int i = 0;
  for (int step = 0; step < tot_steps; ++step) {
    int all_in = 1;
    all_in &= ((best_mv->row + ss_mv[i].row) > x->mv_limits.row_min);
    all_in &= ((best_mv->row + ss_mv[i + 1].row) < x->mv_limits.row_max);
    all_in &= ((best_mv->col + ss_mv[i + 2].col) > x->mv_limits.col_min);
    all_in &= ((best_mv->col + ss_mv[i + 3].col) < x->mv_limits.col_max);
    if (all_in) {
      unsigned int sad_array[4];
      for (int j = 0; j < cfg->searches_per_step; j += 4) {
        const uint8_t *block_offset[4];
        for (int t = 0; t < 4; ++t)
          block_offset[t] = ss_os[i + t] + best_address;
        sad_fn_ptr->sdx4df(what, what_stride, block_offset, in_what_stride,
                           sad_array);
        for (int t = 0; t < 4; ++t, ++i) {
          if (sad_array[t] < bestsad) {
            const MV this_mv = {
              static_cast<int16_t>(best_mv->row + ss_mv[i].row),
              static_cast<int16_t>(best_mv->col + ss_mv[i].col)
            };
            sad_array[t] +=
                mvsad_err_cost(x, &this_mv, &fcenter_mv, sad_per_bit);
            if (sad_array[t] < bestsad) {
              bestsad = sad_array[t];
              best_site = i;
            }
          }
        }
      }
    } else {
      for (int j = 0; j < cfg->searches_per_step; ++j, ++i) {
        const MV this_mv = { static_cast<int16_t>(best_mv->row + ss_mv[i].row),
                             static_cast<int16_t>(best_mv->col +
                                                  ss_mv[i].col) };
        if (this_mv.row >= x->mv_limits.row_min &&
            this_mv.row <= x->mv_limits.row_max &&
            this_mv.col >= x->mv_limits.col_min &&
            this_mv.col <= x->mv_limits.col_max) {
          unsigned int thissad = sad_fn_ptr->sdf(
              what, what_stride, ss_os[i] + best_address, in_what_stride);
          if (thissad < bestsad) {
            thissad += mvsad_err_cost(x, &this_mv, &fcenter_mv, sad_per_bit);
            if (thissad < bestsad) {
              bestsad = thissad;
              best_site = i;
            }
          }
        }
      }
    }
    if (best_site != last_site) {
      best_mv->row += ss_mv[best_site].row;
      best_mv->col += ss_mv[best_site].col;
      best_address += ss_os[best_site];
      last_site = best_site;
    } else if (best_address == in_what) {
      (*num00)++;
    }
  }
  return static_cast<int>(bestsad);
}

int ReferenceRefiningSearchSad(const MACROBLOCK *x, MV *ref_mv,
                               int error_per_bit, int search_range,
                               const vp9_sad_fn_ptr_t *sad_fn_ptr,
                               const MV *center_mv) {
  const MACROBLOCKD *const xd = &x->e_mbd;
  const MV neighbors[4] = { { -1, 0 }, { 0, -1 }, { 0, 1 }, { 1, 0 } };
  const struct buf_2d *const what = &x->plane[0].src;
  const struct buf_2d *const in_what = &xd->plane[0].pre[0];
  const MV fcenter_mv = { static_cast<int16_t>(center_mv->row >> 3),
                          static_cast<int16_t>(center_mv->col >> 3) };
  const uint8_t *best_address =
      in_what->buf + ref_mv->row * in_what->stride + ref_mv->col;
  unsigned int best_sad =
      sad_fn_ptr->sdf(what->buf, what->stride, best_address, in_what->stride) +
      mvsad_err_cost(x, ref_mv, &fcenter_mv, error_per_bit);
  for (int i = 0; i < search_range; ++i) {
    int best_site = -1;
    const int all_in = ((ref_mv->row - 1) > x->mv_limits.row_min) &
                       ((ref_mv->row + 1) < x->mv_limits.row_max) &
                       ((ref_mv->col - 1) > x->mv_limits.col_min) &
                       ((ref_mv->col + 1) < x->mv_limits.col_max);
    if (all_in) {
      unsigned int sads[4];
      const uint8_t *const positions[4] = { best_address - in_what->stride,
                                            best_address - 1, best_address + 1,
                                            best_address + in_what->stride };
      sad_fn_ptr->sdx4df(what->buf, what->stride, positions, in_what->stride,
                         sads);
      for (int j = 0; j < 4; ++j) {
        if (sads[j] < best_sad) {
          const MV mv = { static_cast<int16_t>(ref_mv->row + neighbors[j].row),
                          static_cast<int16_t>(ref_mv->col +
                                               neighbors[j].col) };
          sads[j] += mvsad_err_cost(x, &mv, &fcenter_mv, error_per_bit);
          if (sads[j] < best_sad) {
            best_sad = sads[j];
            best_site = j;
          }
        }
      }
    } else {
      for (int j = 0; j < 4; ++j) {
        const MV mv = { static_cast<int16_t>(ref_mv->row + neighbors[j].row),
                        static_cast<int16_t>(ref_mv->col + neighbors[j].col) };
        if (mv.row >= x->mv_limits.row_min && mv.row <= x->mv_limits.row_max &&
            mv.col >= x->mv_limits.col_min && mv.col <= x->mv_limits.col_max) {
          unsigned int sad =
              sad_fn_ptr->sdf(what->buf, what->stride,
                              in_what->buf + mv.row * in_what->stride + mv.col,
                              in_what->stride);
          if (sad < best_sad) {
            sad += mvsad_err_cost(x, &mv, &fcenter_mv, error_per_bit);
            if (sad < best_sad) {
              best_sad = sad;
              best_site = j;
            }
          }
        }
      }
    }
    if (best_site == -1) {
      break;
    } else {
      ref_mv->row += neighbors[best_site].row;
      ref_mv->col += neighbors[best_site].col;
      best_address = in_what->buf + ref_mv->row * in_what->stride + ref_mv->col;
    }
  }
  return static_cast<int>(best_sad);
}

class MotionVectorFullPelTest : public ::testing::Test {
 protected:
  void SetUp() override { fixture_.reset(new MockMbFixture()); }

  void TearDown() override { fixture_.reset(); }

  MockMbFixture &f() { return *fixture_; }

 private:
  std::unique_ptr<MockMbFixture> fixture_;
};

TEST_F(MotionVectorFullPelTest, SadThreshBoundaryAndStrictTieBreak) {
  MockMbFixture &fix = f();
  const int sp = MAX_MVSEARCH_STEPS - 1;
  const MV center = { 0, 0 };
  MV ref = { 0, 0 };
  MV best = { 0, 0 };
  int num00 = 0;
  // For sadpb = 64, min nonzero MV cost at offset +-1:
  // (300 + 128 + 32) * 64 / 512 = 57.5 -> rounded = 58.
  const int sadpb = 64;
  const uint32_t start_sad = 200;

  // Case 1: sad == bestsad - 58 == 142 => 142 + 58 == 200 == start_sad -> NO
  // update (strict <).
  fix.SetGridSad(-1, 0, 142);
  fix.SetGridSad(1, 0, 142);
  fix.SetGridSad(0, -1, 142);
  fix.SetGridSad(0, 1, 142);
  EXPECT_EQ(vp9_diamond_search_sad_c(&fix.x, &fix.cfg, &ref, start_sad, &best,
                                     sp, sadpb, &num00, &fix.fns, &center),
            200);
  EXPECT_EQ(best.row, 0);
  EXPECT_EQ(best.col, 0);

  // Case 2: sad == 141 => 141 + 58 == 199 < 200, equal tie across all 4 sites
  // must pick t=0 (-1, 0).
  fix.SetGridSad(-1, 0, 141);
  fix.SetGridSad(1, 0, 141);
  fix.SetGridSad(0, -1, 141);
  fix.SetGridSad(0, 1, 141);
  EXPECT_EQ(vp9_diamond_search_sad_c(&fix.x, &fix.cfg, &ref, start_sad, &best,
                                     sp, sadpb, &num00, &fix.fns, &center),
            199);
  EXPECT_EQ(best.row, -1);
  EXPECT_EQ(best.col, 0);

  // Case 3: Refining search tie-break t=2 (0, 1) vs t=3 (1, 0) picks t=2.
  fix.SetGridSad(0, 0, 300);
  fix.SetGridSad(-1, 0, 500);
  fix.SetGridSad(0, -1, 500);
  fix.SetGridSad(0, 1, 141);
  fix.SetGridSad(1, 0, 141);
  ref = { 0, 0 };
  EXPECT_EQ(vp9_refining_search_sad(&fix.x, &ref, sadpb, 1, &fix.fns, &center),
            199);
  EXPECT_EQ(ref.row, 0);
  EXPECT_EQ(ref.col, 1);
}

TEST_F(MotionVectorFullPelTest, SadThreshClampsWhenStartSadBelowMinErrCost) {
  MockMbFixture &fix = f();
  const int sp = MAX_MVSEARCH_STEPS - 1;
  const MV center = { 0, 0 };
  MV ref = { 0, 0 };
  MV best = { 0, 0 };
  int num00 = 0;
  // At sadpb = 64, min_err_cost = 58 > start_sad = 20, so sad_thresh = 0.
  fix.SetGridSad(-1, 0, 0);
  fix.SetGridSad(1, 0, 0);
  fix.SetGridSad(0, -1, 0);
  fix.SetGridSad(0, 1, 0);
  EXPECT_EQ(vp9_diamond_search_sad_c(&fix.x, &fix.cfg, &ref, 20, &best, sp, 64,
                                     &num00, &fix.fns, &center),
            20);
  EXPECT_EQ(best.row, 0);
  EXPECT_EQ(best.col, 0);
  // In refining search, set MV_JOINT_ZERO cost = 0 and center SAD = 15 so
  // best_sad = 15 < min_err_cost = 20, forcing the : 0 clamp in sad_thresh.
  fix.x.nmvjointsadcost[0] = 0;
  fix.SetGridSad(0, 0, 15);
  EXPECT_EQ(vp9_refining_search_sad(&fix.x, &ref, 64, 1, &fix.fns, &center),
            15);
  EXPECT_EQ(ref.row, 0);
  EXPECT_EQ(ref.col, 0);
}

TEST_F(MotionVectorFullPelTest, NonZeroDiffAsymmetricCostsAndZeroCandidate) {
  MockMbFixture &fix = f();
  const int sp = MAX_MVSEARCH_STEPS - 1;
  for (int i = 0; i < 2 * MV_MAX; ++i) {
    const int d = i - MV_MAX;
    fix.cost_r[i] = d == 0 ? 0 : (d < 0 ? 80 - d * 40 : 120 + d * 20);
    fix.cost_c[i] = d == 0 ? 0 : (d < 0 ? 300 - d * 10 : 20 + d * 5);
  }
  // Subcase A: center = (16, -24) -> fcenter = (2, -3), ref = (4, 0) -> (dr,
  // dc) = (2, 3), exercising asymmetric cost0 != cost1 and nonzero offsets.
  const MV center_a = { 16, -24 };
  MV ref_a = { 4, 0 };
  MV best_a = { 0, 0 };
  int num00 = 0;
  fix.SetGridSad(3, 0, 90);
  fix.SetGridSad(5, 0, 150);
  fix.SetGridSad(4, -1, 80);
  fix.SetGridSad(4, 1, 150);
  const int got_a =
      vp9_diamond_search_sad_c(&fix.x, &fix.cfg, &ref_a, 300, &best_a, sp, 64,
                               &num00, &fix.fns, &center_a);
  MV ref_a_copy = ref_a;
  MV exp_best_a = { 0, 0 };
  int exp_num00 = 0;
  const int exp_a =
      ReferenceDiamondSearchSad(&fix.x, &fix.cfg, &ref_a_copy, 300, &exp_best_a,
                                sp, 64, &exp_num00, &fix.fns, &center_a);
  EXPECT_EQ(got_a, exp_a);
  EXPECT_EQ(best_a.row, exp_best_a.row);
  EXPECT_EQ(best_a.col, exp_best_a.col);

  // Subcase B: candidate lands on (0, 0) with fcenter = (0, 0) hitting
  // nmvjointsadcost[0], tested with both high and zero joint0 costs.
  const MV zero_center = { 0, 0 };
  for (int joint0 : { 0, 600 }) {
    fix.x.nmvjointsadcost[0] = joint0;
    fix.SetGridSad(0, 0, 140);
    fix.SetGridSad(1, 0, 200);
    fix.SetGridSad(0, -1, 200);
    fix.SetGridSad(0, 1, 200);
    fix.SetGridSad(2, 0, 200);
    fix.SetGridSad(1, -1, 200);
    fix.SetGridSad(1, 1, 200);
    MV ref_b = { 1, 0 };
    MV ref_b_ref = { 1, 0 };
    EXPECT_EQ(
        vp9_refining_search_sad(&fix.x, &ref_b, 64, 1, &fix.fns, &zero_center),
        ReferenceRefiningSearchSad(&fix.x, &ref_b_ref, 64, 1, &fix.fns,
                                   &zero_center));
    EXPECT_EQ(ref_b.row, ref_b_ref.row);
    EXPECT_EQ(ref_b.col, ref_b_ref.col);
    if (joint0 == 0) {
      EXPECT_EQ(ref_b.row, 0);
      EXPECT_EQ(ref_b.col, 0);
    }
  }
}

TEST_F(MotionVectorFullPelTest, NStepEightSiteDiagThreshAndTightening) {
  MockMbFixture &fix = f();
  vp9_init3smotion_compensation(&fix.cfg, MockSadState::kPreStride);
  const int sp = MAX_MVSEARCH_STEPS - 1;
  const MV center = { 0, 0 };
  MV ref = { 0, 0 };
  MV best = { 0, 0 };
  int num00 = 0;
  const int sadpb = 64;
  const uint32_t start_sad = 200;

  // For sadpb = 64, min diagonal MV cost at (+-1, +-1):
  // (300 + 160 + 160) * 64 / 512 = 77.5 -> rounded = 78.
  fix.SetGridSad(-1, 0, 500);
  fix.SetGridSad(1, 0, 500);
  fix.SetGridSad(0, -1, 500);
  fix.SetGridSad(0, 1, 500);
  fix.SetGridSad(-1, -1, 122);
  fix.SetGridSad(-1, 1, 122);
  fix.SetGridSad(1, -1, 122);
  fix.SetGridSad(1, 1, 122);
  EXPECT_EQ(vp9_diamond_search_sad_c(&fix.x, &fix.cfg, &ref, start_sad, &best,
                                     sp, sadpb, &num00, &fix.fns, &center),
            200);
  EXPECT_EQ(best.row, 0);
  EXPECT_EQ(best.col, 0);

  fix.SetGridSad(-1, -1, 121);
  fix.SetGridSad(-1, 1, 121);
  fix.SetGridSad(1, -1, 121);
  fix.SetGridSad(1, 1, 121);
  EXPECT_EQ(vp9_diamond_search_sad_c(&fix.x, &fix.cfg, &ref, start_sad, &best,
                                     sp, sadpb, &num00, &fix.fns, &center),
            199);
  EXPECT_EQ(best.row, -1);
  EXPECT_EQ(best.col, -1);

  // j == 0 improves bestsad to 158 at (0, 1); j == 4 tightens sad_thresh to 80.
  fix.SetGridSad(0, 1, 100);
  fix.SetGridSad(-1, -1, 80);
  fix.SetGridSad(-1, 1, 80);
  fix.SetGridSad(1, -1, 80);
  fix.SetGridSad(1, 1, 80);
  best = { 0, 0 };
  EXPECT_EQ(vp9_diamond_search_sad_c(&fix.x, &fix.cfg, &ref, start_sad, &best,
                                     sp, sadpb, &num00, &fix.fns, &center),
            158);
  EXPECT_EQ(best.row, 0);
  EXPECT_EQ(best.col, 1);

  fix.SetGridSad(1, -1, 79);
  best = { 0, 0 };
  EXPECT_EQ(vp9_diamond_search_sad_c(&fix.x, &fix.cfg, &ref, start_sad, &best,
                                     sp, sadpb, &num00, &fix.fns, &center),
            157);
  EXPECT_EQ(best.row, 1);
  EXPECT_EQ(best.col, -1);
}

TEST_F(MotionVectorFullPelTest, RefiningSearchAsymmetricTieBreakAndThresh) {
  MockMbFixture &fix = f();
  const MV center = { 0, 0 };
  const int sadpb = 64;
  // At (0, 0), MV_JOINT_ZERO cost is (600 * 64 + 256) / 512 = 75, so
  // best_sad starts at 125 + 75 = 200 and sad_thresh = 200 - 58 = 142.
  fix.SetGridSad(0, 0, 125);

  fix.SetGridSad(-1, 0, 142);
  fix.SetGridSad(0, -1, 142);
  fix.SetGridSad(0, 1, 142);
  fix.SetGridSad(1, 0, 142);
  MV ref = { 0, 0 };
  EXPECT_EQ(vp9_refining_search_sad(&fix.x, &ref, sadpb, 1, &fix.fns, &center),
            200);
  EXPECT_EQ(ref.row, 0);
  EXPECT_EQ(ref.col, 0);

  fix.SetGridSad(-1, 0, 500);
  fix.SetGridSad(0, -1, 141);
  fix.SetGridSad(0, 1, 141);
  fix.SetGridSad(1, 0, 500);
  ref = { 0, 0 };
  EXPECT_EQ(vp9_refining_search_sad(&fix.x, &ref, sadpb, 1, &fix.fns, &center),
            199);
  EXPECT_EQ(ref.row, 0);
  EXPECT_EQ(ref.col, -1);

  fix.SetGridSad(1, 0, 140);
  ref = { 0, 0 };
  EXPECT_EQ(vp9_refining_search_sad(&fix.x, &ref, sadpb, 1, &fix.fns, &center),
            198);
  EXPECT_EQ(ref.row, 1);
  EXPECT_EQ(ref.col, 0);
}

TEST_F(MotionVectorFullPelTest, MvLimitsBoundaryAllInZero) {
  MockMbFixture &fix = f();
  const int sp = MAX_MVSEARCH_STEPS - 1;
  const MV center = { 0, 0 };
  MV ref = { 0, 0 };
  MV best = { 0, 0 };
  int num00 = 0;
  fix.SetMvLimits(0, 1, 0, 1);  // Only (0, 0), (1, 0), (0, 1) are in bounds.
  fix.SetGridSad(-1, 0, 1);
  fix.SetGridSad(0, -1, 1);
  fix.SetGridSad(1, 0, 100);
  fix.SetGridSad(0, 1, 80);
  EXPECT_EQ(vp9_diamond_search_sad_c(&fix.x, &fix.cfg, &ref, 200, &best, sp, 64,
                                     &num00, &fix.fns, &center),
            138);
  EXPECT_EQ(best.row, 0);
  EXPECT_EQ(best.col, 1);
  EXPECT_EQ(fix.sad.sdx4df_calls, 0);
}

TEST_F(MotionVectorFullPelTest, RefiningSearchMvLimitsBoundaryAllInZero) {
  MockMbFixture &fix = f();
  const MV center = { 0, 0 };
  MV ref = { 0, 0 };
  fix.SetMvLimits(0, 1, 0, 1);  // Only (0, 0), (1, 0), (0, 1) are in bounds.
  fix.SetGridSad(0, 0, 125);
  fix.SetGridSad(-1, 0, 1);
  fix.SetGridSad(0, -1, 1);
  fix.SetGridSad(1, 0, 100);
  fix.SetGridSad(0, 1, 80);
  EXPECT_EQ(vp9_refining_search_sad(&fix.x, &ref, 64, 1, &fix.fns, &center),
            138);
  EXPECT_EQ(ref.row, 0);
  EXPECT_EQ(ref.col, 1);
  EXPECT_EQ(fix.sad.sdx4df_calls, 0);
}

TEST_F(MotionVectorFullPelTest, ZeroedSearchSiteConfigAndZeroSteps) {
  MockMbFixture &fix = f();
  search_site_config zero_cfg;
  std::memset(&zero_cfg, 0, sizeof(zero_cfg));
  const MV center = { 0, 0 };
  MV ref = { 3, -5 };
  MV best = { 0, 0 };
  int num00 = -1;

  EXPECT_EQ(vp9_diamond_search_sad_c(&fix.x, &zero_cfg, &ref, 250, &best, 0, 64,
                                     &num00, &fix.fns, &center),
            250);
  EXPECT_EQ(best.row, 3);
  EXPECT_EQ(best.col, -5);
  EXPECT_EQ(num00, 0);
  EXPECT_EQ(fix.sad.sdx4df_calls, 0);

  // search_param == total_steps => tot_steps == 0 on initialized cfg.
  best = { 0, 0 };
  num00 = -1;
  EXPECT_EQ(vp9_diamond_search_sad_c(&fix.x, &fix.cfg, &ref, 123, &best,
                                     fix.cfg.total_steps, 64, &num00, &fix.fns,
                                     &center),
            123);
  EXPECT_EQ(best.row, 3);
  EXPECT_EQ(best.col, -5);
  EXPECT_EQ(num00, 0);
  EXPECT_EQ(fix.sad.sdx4df_calls, 0);
}

TEST_F(MotionVectorFullPelTest, RandomizedDifferentialMatchesReference) {
  MockMbFixture &fix = f();
  uint64_t rng = 0x5eed1234u;
  auto next_u32 = [&rng]() -> uint32_t {
    rng = (rng * 1664525ULL + 1013904223ULL) & 0xffffffffULL;
    return static_cast<uint32_t>(rng);
  };
  auto next_range = [&next_u32](int lo, int hi) -> int {
    return lo +
           static_cast<int>(next_u32() % static_cast<uint32_t>(hi - lo + 1));
  };

  for (int trial = 0; trial < 300; ++trial) {
    if ((trial & 1) == 0) {
      vp9_init_dsmotion_compensation(&fix.cfg, MockSadState::kPreStride);
    } else {
      vp9_init3smotion_compensation(&fix.cfg, MockSadState::kPreStride);
    }
    for (int k = 0; k < 4; ++k) {
      fix.x.nmvjointsadcost[k] = next_range(0, 700);
    }
    for (int i = -160; i <= 160; ++i) {
      fix.x.nmvsadcost[0][i] = next_range(0, 600);
      fix.x.nmvsadcost[1][i] = next_range(0, 600);
    }
    // Fill active [-128, 128] x [-128, 128] SAD region around origin.
    for (int r = -128; r <= 128; ++r) {
      for (int c = -128; c <= 128; ++c) {
        fix.SetGridSad(r, c, static_cast<unsigned int>(next_range(0, 400)));
      }
    }
    const MV center = { static_cast<int16_t>(next_range(-16, 16) * 8),
                        static_cast<int16_t>(next_range(-16, 16) * 8) };
    MV ref = { static_cast<int16_t>(next_range(-20, 20)),
               static_cast<int16_t>(next_range(-20, 20)) };
    const int sp = next_range(MAX_MVSEARCH_STEPS - 4, MAX_MVSEARCH_STEPS - 1);
    const int sadpb = next_range(0, 256);
    const uint32_t start_sad = static_cast<uint32_t>(next_range(0, 600));
    if ((trial % 5) == 0) {
      fix.SetMvLimits(ref.col - next_range(1, 6), ref.col + next_range(1, 6),
                      ref.row - next_range(1, 6), ref.row + next_range(1, 6));
    } else {
      fix.SetMvLimits(-120, 120, -120, 120);
    }

    MV got_best = { 0, 0 };
    MV exp_best = { 0, 0 };
    MV ref_copy1 = ref;
    MV ref_copy2 = ref;
    int got_num00 = -1;
    int exp_num00 = -1;
    const int got_sad = vp9_diamond_search_sad_c(
        &fix.x, &fix.cfg, &ref_copy1, start_sad, &got_best, sp, sadpb,
        &got_num00, &fix.fns, &center);
    const int exp_sad = ReferenceDiamondSearchSad(
        &fix.x, &fix.cfg, &ref_copy2, start_sad, &exp_best, sp, sadpb,
        &exp_num00, &fix.fns, &center);
    ASSERT_EQ(got_sad, exp_sad) << "diamond trial=" << trial;
    ASSERT_EQ(got_best.row, exp_best.row) << "diamond trial=" << trial;
    ASSERT_EQ(got_best.col, exp_best.col) << "diamond trial=" << trial;
    ASSERT_EQ(got_num00, exp_num00) << "diamond trial=" << trial;

    MV r_got = ref;
    MV r_exp = ref;
    const int search_range = next_range(1, 5);
    const int r_got_sad = vp9_refining_search_sad(
        &fix.x, &r_got, sadpb, search_range, &fix.fns, &center);
    const int r_exp_sad = ReferenceRefiningSearchSad(
        &fix.x, &r_exp, sadpb, search_range, &fix.fns, &center);
    ASSERT_EQ(r_got_sad, r_exp_sad) << "refining trial=" << trial;
    ASSERT_EQ(r_got.row, r_exp.row) << "refining trial=" << trial;
    ASSERT_EQ(r_got.col, r_exp.col) << "refining trial=" << trial;
  }
}

}  // namespace

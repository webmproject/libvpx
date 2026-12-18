/*
 *  Copyright (c) 2026 The WebM project authors. All Rights Reserved.
 *
 *  Use of this source code is governed by a BSD-style license
 *  that can be found in the LICENSE file in the root of the source
 *  tree. An additional intellectual property rights grant can be found
 *  in the file PATENTS.  All contributing project authors may
 *  be found in the AUTHORS file in the root of the source tree.
 */

#include <climits>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <vector>

#include "gtest/gtest.h"

#include "./vp9_rtcd.h"
#include "./vpx_dsp_rtcd.h"
#include "test/register_state_check.h"
#include "vp9/common/vp9_entropymv.h"
#include "vp9/common/vp9_reconinter.h"
#include "vp9/common/vp9_scale.h"
#include "vp9/encoder/vp9_encoder.h"
#include "vp9/encoder/vp9_mcomp.h"
#include "vp9/encoder/vp9_speed_features.h"
#include "vpx_config.h"
#include "vpx_ports/compiler_attributes.h"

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
  int sdx4df_calls = 0;
  int sdf_calls = 0;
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
  if (g_mock_sad != nullptr) ++g_mock_sad->sdf_calls;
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

  MockMbFixture() : sad{} {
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

VPX_NO_UNSIGNED_OVERFLOW_CHECK uint32_t NextU32(uint64_t *rng) {
  *rng = *rng * 6364136223846793005ULL + 1442695040888963407ULL;
  return static_cast<uint32_t>(*rng >> 32);
}

int NextRange(uint64_t *rng, int lo, int hi) {
  return lo +
         static_cast<int>(NextU32(rng) % static_cast<uint32_t>(hi - lo + 1));
}

struct RandomTrialParams {
  MV center;
  MV ref;
  int sp;
  int sadpb;
  uint32_t start_sad;
};

RandomTrialParams SetupRandomTrial(MockMbFixture *fix, uint64_t *rng) {
  RandomTrialParams params;
  if ((NextU32(rng) & 1) == 0) {
    vp9_init_dsmotion_compensation(&fix->cfg, MockSadState::kPreStride);
  } else {
    vp9_init3smotion_compensation(&fix->cfg, MockSadState::kPreStride);
  }
  for (int k = 0; k < 4; ++k) {
    fix->x.nmvjointsadcost[k] = NextRange(rng, 0, 700);
  }
  for (int i = -160; i <= 160; ++i) {
    fix->x.nmvsadcost[0][i] = NextRange(rng, 0, 600);
    fix->x.nmvsadcost[1][i] = NextRange(rng, 0, 600);
  }
  // Fill active [-128, 128] x [-128, 128] SAD region around origin.
  for (int r = -128; r <= 128; ++r) {
    for (int c = -128; c <= 128; ++c) {
      fix->SetGridSad(r, c, static_cast<unsigned int>(NextRange(rng, 0, 400)));
    }
  }
  params.center = { static_cast<int16_t>(NextRange(rng, -16, 16) * 8),
                    static_cast<int16_t>(NextRange(rng, -16, 16) * 8) };
  params.ref = { static_cast<int16_t>(NextRange(rng, -20, 20)),
                 static_cast<int16_t>(NextRange(rng, -20, 20)) };
  params.sp = NextRange(rng, MAX_MVSEARCH_STEPS - 4, MAX_MVSEARCH_STEPS - 1);
  params.sadpb = NextRange(rng, 0, 256);
  params.start_sad = static_cast<uint32_t>(NextRange(rng, 0, 600));
  if ((NextU32(rng) % 5) == 0) {
    fix->SetMvLimits(params.ref.col - NextRange(rng, 1, 6),
                     params.ref.col + NextRange(rng, 1, 6),
                     params.ref.row - NextRange(rng, 1, 6),
                     params.ref.row + NextRange(rng, 1, 6));
  } else {
    fix->SetMvLimits(-120, 120, -120, 120);
  }
  return params;
}

class MotionVectorFullPelTest : public ::testing::Test {
 protected:
  void SetUp() override { fixture_.reset(new MockMbFixture()); }

  void TearDown() override { fixture_.reset(); }

  MockMbFixture &f() { return *fixture_; }

 private:
  std::unique_ptr<MockMbFixture> fixture_;
};

TEST_F(MotionVectorFullPelTest, RefiningSearchTieBreakAndThreshClamp) {
  MockMbFixture &fix = f();
  const MV center = { 0, 0 };
  const int sadpb = 64;

  // Refining search tie-break t=2 (0, 1) vs t=3 (1, 0) picks t=2.
  fix.SetGridSad(0, 0, 300);
  fix.SetGridSad(-1, 0, 500);
  fix.SetGridSad(0, -1, 500);
  fix.SetGridSad(0, 1, 141);
  fix.SetGridSad(1, 0, 141);
  MV ref = { 0, 0 };
  EXPECT_EQ(vp9_refining_search_sad(&fix.x, &ref, sadpb, 1, &fix.fns, &center),
            199);
  EXPECT_EQ(ref.row, 0);
  EXPECT_EQ(ref.col, 1);

  // Set MV_JOINT_ZERO cost = 0 and center SAD = 15 so best_sad = 15 <
  // min_err_cost = 20, forcing the : 0 clamp in sad_thresh.
  fix.x.nmvjointsadcost[0] = 0;
  fix.SetGridSad(0, 0, 15);
  fix.SetGridSad(-1, 0, 0);
  fix.SetGridSad(1, 0, 0);
  fix.SetGridSad(0, -1, 0);
  fix.SetGridSad(0, 1, 0);
  ref = { 0, 0 };
  EXPECT_EQ(vp9_refining_search_sad(&fix.x, &ref, sadpb, 1, &fix.fns, &center),
            15);
  EXPECT_EQ(ref.row, 0);
  EXPECT_EQ(ref.col, 0);
}

TEST_F(MotionVectorFullPelTest, RefiningSearchZeroCandidate) {
  MockMbFixture &fix = f();
  for (int i = 0; i < 2 * MV_MAX; ++i) {
    const int d = i - MV_MAX;
    fix.cost_r[i] = d == 0 ? 0 : (d < 0 ? 80 - d * 40 : 120 + d * 20);
    fix.cost_c[i] = d == 0 ? 0 : (d < 0 ? 300 - d * 10 : 20 + d * 5);
  }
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

TEST_F(MotionVectorFullPelTest,
       RefiningSearchRandomizedDifferentialMatchesReference) {
  MockMbFixture &fix = f();
  uint64_t rng = 0x5eed1234u;
  for (int trial = 0; trial < 300; ++trial) {
    const RandomTrialParams params = SetupRandomTrial(&fix, &rng);
    MV r_got = params.ref;
    MV r_exp = params.ref;
    const int search_range = NextRange(&rng, 1, 5);
    const int r_got_sad = vp9_refining_search_sad(
        &fix.x, &r_got, params.sadpb, search_range, &fix.fns, &params.center);
    const int r_exp_sad = ReferenceRefiningSearchSad(
        &fix.x, &r_exp, params.sadpb, search_range, &fix.fns, &params.center);
    ASSERT_EQ(r_got_sad, r_exp_sad) << "refining trial=" << trial;
    ASSERT_EQ(r_got.row, r_exp.row) << "refining trial=" << trial;
    ASSERT_EQ(r_got.col, r_exp.col) << "refining trial=" << trial;
  }
}

class Vp9DiamondSearchSadTest
    : public ::testing::TestWithParam<vp9_diamond_search_fn_t> {
 protected:
  void SetUp() override {
    fixture_.reset(new MockMbFixture());
    fn_ = GetParam();
  }

  void TearDown() override { fixture_.reset(); }

  MockMbFixture &f() { return *fixture_; }

  int RunDiamond(const search_site_config *cfg, const MV &ref_mv,
                 uint32_t start_mv_sad, MV *best_mv, int search_param,
                 int sad_per_bit, int *num00, const MV &center_mv) {
    MV ref = ref_mv;
    int sad = 0;
    ASM_REGISTER_STATE_CHECK(sad = fn_(&f().x, cfg, &ref, start_mv_sad, best_mv,
                                       search_param, sad_per_bit, num00,
                                       &f().fns, &center_mv));
    return sad;
  }

  int RunDiamond(const MV &ref_mv, uint32_t start_mv_sad, MV *best_mv,
                 int search_param, int sad_per_bit, int *num00,
                 const MV &center_mv) {
    return RunDiamond(&f().cfg, ref_mv, start_mv_sad, best_mv, search_param,
                      sad_per_bit, num00, center_mv);
  }

 private:
  std::unique_ptr<MockMbFixture> fixture_;
  vp9_diamond_search_fn_t fn_ = nullptr;
};

TEST_P(Vp9DiamondSearchSadTest, SadThreshBoundaryAndStrictTieBreak) {
  MockMbFixture &fix = f();
  const int sp = MAX_MVSEARCH_STEPS - 1;
  const MV center = { 0, 0 };
  const MV ref = { 0, 0 };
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
  EXPECT_EQ(RunDiamond(ref, start_sad, &best, sp, sadpb, &num00, center), 200);
  EXPECT_EQ(best.row, 0);
  EXPECT_EQ(best.col, 0);
  EXPECT_EQ(num00, 1);

  // Case 2: sad == 141 => 141 + 58 == 199 < 200, equal tie across all 4 sites
  // must pick t=0 (-1, 0).
  fix.SetGridSad(-1, 0, 141);
  fix.SetGridSad(1, 0, 141);
  fix.SetGridSad(0, -1, 141);
  fix.SetGridSad(0, 1, 141);
  EXPECT_EQ(RunDiamond(ref, start_sad, &best, sp, sadpb, &num00, center), 199);
  EXPECT_EQ(best.row, -1);
  EXPECT_EQ(best.col, 0);
  EXPECT_EQ(num00, 0);
}

TEST_P(Vp9DiamondSearchSadTest, SadThreshClampsWhenStartSadBelowMinErrCost) {
  MockMbFixture &fix = f();
  const int sp = MAX_MVSEARCH_STEPS - 1;
  const MV center = { 0, 0 };
  const MV ref = { 0, 0 };
  MV best = { 0, 0 };
  int num00 = 0;
  // At sadpb = 64, min_err_cost = 58 > start_sad = 20, so sad_thresh = 0.
  fix.SetGridSad(-1, 0, 0);
  fix.SetGridSad(1, 0, 0);
  fix.SetGridSad(0, -1, 0);
  fix.SetGridSad(0, 1, 0);
  EXPECT_EQ(RunDiamond(ref, 20, &best, sp, 64, &num00, center), 20);
  EXPECT_EQ(best.row, 0);
  EXPECT_EQ(best.col, 0);
}

TEST_P(Vp9DiamondSearchSadTest, NonZeroDiffAsymmetricCosts) {
  MockMbFixture &fix = f();
  const int sp = MAX_MVSEARCH_STEPS - 1;
  for (int i = 0; i < 2 * MV_MAX; ++i) {
    const int d = i - MV_MAX;
    fix.cost_r[i] = d == 0 ? 0 : (d < 0 ? 80 - d * 40 : 120 + d * 20);
    fix.cost_c[i] = d == 0 ? 0 : (d < 0 ? 300 - d * 10 : 20 + d * 5);
  }
  const MV center_a = { 16, -24 };
  const MV ref_a = { 4, 0 };
  MV best_a = { 0, 0 };
  int num00 = 0;
  fix.SetGridSad(3, 0, 90);
  fix.SetGridSad(5, 0, 150);
  fix.SetGridSad(4, -1, 80);
  fix.SetGridSad(4, 1, 150);
  const int got_a = RunDiamond(ref_a, 300, &best_a, sp, 64, &num00, center_a);
  MV ref_a_copy = ref_a;
  MV exp_best_a = { 0, 0 };
  int exp_num00 = 0;
  const int exp_a =
      ReferenceDiamondSearchSad(&fix.x, &fix.cfg, &ref_a_copy, 300, &exp_best_a,
                                sp, 64, &exp_num00, &fix.fns, &center_a);
  EXPECT_EQ(got_a, exp_a);
  EXPECT_EQ(best_a.row, exp_best_a.row);
  EXPECT_EQ(best_a.col, exp_best_a.col);
  EXPECT_EQ(num00, exp_num00);
}

TEST_P(Vp9DiamondSearchSadTest, NStepEightSiteDiagThreshAndTightening) {
  MockMbFixture &fix = f();
  vp9_init3smotion_compensation(&fix.cfg, MockSadState::kPreStride);
  const int sp = MAX_MVSEARCH_STEPS - 1;
  const MV center = { 0, 0 };
  const MV ref = { 0, 0 };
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
  EXPECT_EQ(RunDiamond(ref, start_sad, &best, sp, sadpb, &num00, center), 200);
  EXPECT_EQ(best.row, 0);
  EXPECT_EQ(best.col, 0);

  fix.SetGridSad(-1, -1, 121);
  fix.SetGridSad(-1, 1, 121);
  fix.SetGridSad(1, -1, 121);
  fix.SetGridSad(1, 1, 121);
  EXPECT_EQ(RunDiamond(ref, start_sad, &best, sp, sadpb, &num00, center), 199);
  EXPECT_EQ(best.row, -1);
  EXPECT_EQ(best.col, -1);

  // j == 0 improves bestsad to 158 at (0, 1); j == 4 tightens sad_thresh to 80.
  fix.SetGridSad(0, 1, 100);
  fix.SetGridSad(-1, -1, 80);
  fix.SetGridSad(-1, 1, 80);
  fix.SetGridSad(1, -1, 80);
  fix.SetGridSad(1, 1, 80);
  best = { 0, 0 };
  EXPECT_EQ(RunDiamond(ref, start_sad, &best, sp, sadpb, &num00, center), 158);
  EXPECT_EQ(best.row, 0);
  EXPECT_EQ(best.col, 1);

  fix.SetGridSad(1, -1, 79);
  best = { 0, 0 };
  EXPECT_EQ(RunDiamond(ref, start_sad, &best, sp, sadpb, &num00, center), 157);
  EXPECT_EQ(best.row, 1);
  EXPECT_EQ(best.col, -1);
}

TEST_P(Vp9DiamondSearchSadTest, AllCandidatesOutOfBoundsSkipsSad) {
  MockMbFixture &fix = f();
  for (int use_8_site : { 0, 1 }) {
    if (use_8_site) {
      vp9_init3smotion_compensation(&fix.cfg, MockSadState::kPreStride);
    } else {
      vp9_init_dsmotion_compensation(&fix.cfg, MockSadState::kPreStride);
    }
    fix.sad.sdx4df_calls = 0;
    fix.sad.sdf_calls = 0;
    fix.SetMvLimits(-3, 3, -3, 3);
    // Start at sp = MAX_MVSEARCH_STEPS - 4 (step=8, 4, 2, 1): first two steps
    // (step=8, 4) are completely out of [-3, 3]^2 bounds, while step=2, 1 hit
    // in-bounds candidates and preserve exact num00 counts.
    const MV center = { 0, 0 };
    const MV ref = { 0, 0 };
    MV best = { 0, 0 };
    int num00 = -1;
    const int sp = MAX_MVSEARCH_STEPS - 4;
    EXPECT_EQ(RunDiamond(ref, 200, &best, sp, 64, &num00, center), 200);
    EXPECT_EQ(best.row, 0);
    EXPECT_EQ(best.col, 0);
    EXPECT_EQ(num00, 4);
    EXPECT_EQ(fix.sad.sdx4df_calls, use_8_site ? 4 : 2);
    EXPECT_EQ(fix.sad.sdf_calls, 0);
  }
}

TEST_P(Vp9DiamondSearchSadTest, ZeroedSearchSiteConfigAndZeroSteps) {
  MockMbFixture &fix = f();
  search_site_config zero_cfg;
  std::memset(&zero_cfg, 0, sizeof(zero_cfg));
  const MV center = { 0, 0 };
  MV ref = { 3, -5 };
  MV best = { 0, 0 };
  int num00 = -1;

  EXPECT_EQ(RunDiamond(&zero_cfg, ref, 250, &best, 0, 64, &num00, center), 250);
  EXPECT_EQ(best.row, 3);
  EXPECT_EQ(best.col, -5);
  EXPECT_EQ(num00, 0);
  EXPECT_EQ(fix.sad.sdx4df_calls, 0);

  best = { 0, 0 };
  num00 = -1;
  EXPECT_EQ(
      RunDiamond(ref, 123, &best, fix.cfg.total_steps, 64, &num00, center),
      123);
  EXPECT_EQ(best.row, 3);
  EXPECT_EQ(best.col, -5);
  EXPECT_EQ(num00, 0);
  EXPECT_EQ(fix.sad.sdx4df_calls, 0);
}

TEST_P(Vp9DiamondSearchSadTest, MvLimitsBoundaryAllInZero) {
  MockMbFixture &fix = f();
  const int sp = MAX_MVSEARCH_STEPS - 1;
  const MV center = { 0, 0 };
  const MV ref = { 0, 0 };
  MV best = { 0, 0 };
  int num00 = 0;
  fix.SetMvLimits(0, 1, 0, 1);  // Only (0, 0), (1, 0), (0, 1) are in bounds.
  fix.SetGridSad(-1, 0, 1);
  fix.SetGridSad(0, -1, 1);
  fix.SetGridSad(1, 0, 100);
  fix.SetGridSad(0, 1, 80);
  EXPECT_EQ(RunDiamond(ref, 200, &best, sp, 64, &num00, center), 138);
  EXPECT_EQ(best.row, 0);
  EXPECT_EQ(best.col, 1);
  EXPECT_EQ(fix.sad.sdx4df_calls, 0);
  EXPECT_EQ(fix.sad.sdf_calls, 2);
}

TEST_P(Vp9DiamondSearchSadTest, InclusiveMvLimitsBoundary) {
  MockMbFixture &fix = f();
  const int sp = MAX_MVSEARCH_STEPS - 1;
  const MV center = { 0, 0 };
  const MV ref = { 0, 0 };
  fix.SetMvLimits(-1, 1, -1, 1);

  for (int use_8_site : { 0, 1 }) {
    if (use_8_site) {
      vp9_init3smotion_compensation(&fix.cfg, MockSadState::kPreStride);
    } else {
      vp9_init_dsmotion_compensation(&fix.cfg, MockSadState::kPreStride);
    }
    fix.SetGridSad(-1, 0, 150);
    fix.SetGridSad(1, 0, 120);
    fix.SetGridSad(0, -1, 130);
    fix.SetGridSad(0, 1, 120);
    fix.SetGridSad(-1, -1, 90);
    fix.SetGridSad(-1, 1, 80);
    fix.SetGridSad(1, -1, 80);
    fix.SetGridSad(1, 1, 110);

    MV best = { 0, 0 };
    int num00 = -1;
    fix.sad.sdx4df_calls = 0;
    fix.sad.sdf_calls = 0;
    const int got_sad = RunDiamond(ref, 300, &best, sp, 64, &num00, center);

    if (GetParam() == &vp9_diamond_search_sad_c) {
      EXPECT_EQ(fix.sad.sdx4df_calls, 0);
      EXPECT_EQ(fix.sad.sdf_calls, use_8_site ? 8 : 4);
    }
#if HAVE_AVX2
    if (GetParam() == &vp9_diamond_search_sad_avx2) {
      EXPECT_EQ(fix.sad.sdx4df_calls, use_8_site ? 2 : 1);
      EXPECT_EQ(fix.sad.sdf_calls, 0);
    }
#endif  // HAVE_AVX2

    MV c_ref = ref;
    MV c_best = { 0, 0 };
    int c_num00 = -1;
    const int c_sad =
        vp9_diamond_search_sad_c(&fix.x, &fix.cfg, &c_ref, 300, &c_best, sp, 64,
                                 &c_num00, &fix.fns, &center);
    EXPECT_EQ(got_sad, c_sad);
    EXPECT_EQ(best.row, c_best.row);
    EXPECT_EQ(best.col, c_best.col);
    EXPECT_EQ(num00, c_num00);
    EXPECT_EQ(best.row, use_8_site ? -1 : 1);
    EXPECT_EQ(best.col, use_8_site ? 1 : 0);
    EXPECT_EQ(num00, 0);
  }
}

TEST_P(Vp9DiamondSearchSadTest, Num00DoesNotIncrementAfterMoveAndStall) {
  MockMbFixture &fix = f();
  const int sp = MAX_MVSEARCH_STEPS - 2;  // 2 steps: step 2 then step 1.
  const MV center = { 0, 0 };
  const MV ref = { 0, 0 };
  MV best = { 0, 0 };
  int num00 = -1;
  // Move from (0, 0) to (-2, 0) on first step (SAD=100, cost=62 -> 162), then
  // stall at (-2, 0) on step 1 (all neighbors > 162): num00 must stay 0.
  fix.SetGridSad(-2, 0, 100);
  EXPECT_EQ(RunDiamond(ref, 400, &best, sp, 64, &num00, center), 162);
  EXPECT_EQ(best.row, -2);
  EXPECT_EQ(best.col, 0);
  EXPECT_EQ(num00, 0);
}

TEST_P(Vp9DiamondSearchSadTest, RandomizedDifferentialMatchesReference) {
  MockMbFixture &fix = f();
  uint64_t rng = 0x5eed1234u;
  for (int trial = 0; trial < 300; ++trial) {
    const RandomTrialParams params = SetupRandomTrial(&fix, &rng);
    MV got_best = { 0, 0 };
    MV exp_best = { 0, 0 };
    MV ref_copy = params.ref;
    int got_num00 = -1;
    int exp_num00 = -1;
    const int got_sad =
        RunDiamond(params.ref, params.start_sad, &got_best, params.sp,
                   params.sadpb, &got_num00, params.center);
    const int exp_sad = ReferenceDiamondSearchSad(
        &fix.x, &fix.cfg, &ref_copy, params.start_sad, &exp_best, params.sp,
        params.sadpb, &exp_num00, &fix.fns, &params.center);
    ASSERT_EQ(got_sad, exp_sad) << "diamond trial=" << trial;
    ASSERT_EQ(got_best.row, exp_best.row) << "diamond trial=" << trial;
    ASSERT_EQ(got_best.col, exp_best.col) << "diamond trial=" << trial;
    ASSERT_EQ(got_num00, exp_num00) << "diamond trial=" << trial;
  }
}

INSTANTIATE_TEST_SUITE_P(C, Vp9DiamondSearchSadTest,
                         ::testing::Values(&vp9_diamond_search_sad_c));

#if HAVE_AVX2
INSTANTIATE_TEST_SUITE_P(AVX2, Vp9DiamondSearchSadTest,
                         ::testing::Values(&vp9_diamond_search_sad_avx2));
#endif  // HAVE_AVX2

int g_mesh_sdf_calls = 0;
bool g_check_mesh_bounds = false;
MvLimits g_mesh_limits = { 0, 0, 0, 0 };

void VerifyMeshPtrInBounds(const uint8_t *ref) {
  if (!g_check_mesh_bounds || g_mock_sad == nullptr) return;
  const std::ptrdiff_t off = ref - g_mock_sad->pre_buf;
  const int r =
      static_cast<int>(off / MockSadState::kPreStride) - MockSadState::kCenter;
  const int c =
      static_cast<int>(off % MockSadState::kPreStride) - MockSadState::kCenter;
  EXPECT_GE(r, g_mesh_limits.row_min);
  EXPECT_LE(r, g_mesh_limits.row_max);
  EXPECT_GE(c, g_mesh_limits.col_min);
  EXPECT_LE(c, g_mesh_limits.col_max);
}

unsigned int MockMeshSdf(const uint8_t *src, int src_stride, const uint8_t *ref,
                         int ref_stride) {
  (void)src;
  (void)src_stride;
  (void)ref_stride;
  ++g_mesh_sdf_calls;
  VerifyMeshPtrInBounds(ref);
  return LookupMockSad(ref);
}

void MockMeshSdx4df(const uint8_t *src, int src_stride,
                    const uint8_t *const ref_array[4], int ref_stride,
                    unsigned int sad_array[4]) {
  for (int i = 0; i < 4; ++i) VerifyMeshPtrInBounds(ref_array[i]);
  MockSdx4df(src, src_stride, ref_array, ref_stride, sad_array);
}

unsigned int MockMeshVf(const uint8_t *src_ptr, int src_stride,
                        const uint8_t *ref_ptr, int ref_stride,
                        unsigned int *sse) {
  (void)src_ptr;
  (void)src_stride;
  (void)ref_stride;
  *sse = 0;
  return LookupMockSad(ref_ptr);
}

// Pre-CL exhaustive_mesh_search reference verifying bit-exact parity.
int ReferenceExhaustiveMeshSearch(const MACROBLOCK *x, MV *ref_mv, MV *best_mv,
                                  int range, int step, int sad_per_bit,
                                  const vp9_variance_fn_ptr_t *fn_ptr,
                                  const MV *center_mv) {
  const MACROBLOCKD *const xd = &x->e_mbd;
  const struct buf_2d *const what = &x->plane[0].src;
  const struct buf_2d *const in_what = &xd->plane[0].pre[0];
  MV fcenter_mv = { center_mv->row, center_mv->col };
  unsigned int best_sad = INT_MAX;
  clamp_mv(&fcenter_mv, x->mv_limits.col_min, x->mv_limits.col_max,
           x->mv_limits.row_min, x->mv_limits.row_max);
  *best_mv = fcenter_mv;
  best_sad =
      fn_ptr->sdf(what->buf, what->stride,
                  get_buf_from_mv(in_what, &fcenter_mv), in_what->stride) +
      mvsad_err_cost(x, &fcenter_mv, ref_mv, sad_per_bit);
  const int start_row = VPXMAX(-range, x->mv_limits.row_min - fcenter_mv.row);
  const int start_col = VPXMAX(-range, x->mv_limits.col_min - fcenter_mv.col);
  const int end_row = VPXMIN(range, x->mv_limits.row_max - fcenter_mv.row);
  const int end_col = VPXMIN(range, x->mv_limits.col_max - fcenter_mv.col);
  const int col_step = (step > 1) ? step : 4;
  for (int r = start_row; r <= end_row; r += step) {
    for (int c = start_col; c <= end_col; c += col_step) {
      if (step > 1) {
        const MV mv = { static_cast<int16_t>(fcenter_mv.row + r),
                        static_cast<int16_t>(fcenter_mv.col + c) };
        unsigned int sad =
            fn_ptr->sdf(what->buf, what->stride, get_buf_from_mv(in_what, &mv),
                        in_what->stride);
        if (sad < best_sad) {
          sad += mvsad_err_cost(x, &mv, ref_mv, sad_per_bit);
          if (sad < best_sad) {
            best_sad = sad;
            *best_mv = mv;
          }
        }
      } else {
        if (c + 3 <= end_col) {
          unsigned int sads[4];
          const uint8_t *addrs[4];
          for (int i = 0; i < 4; ++i) {
            const MV mv = { static_cast<int16_t>(fcenter_mv.row + r),
                            static_cast<int16_t>(fcenter_mv.col + c + i) };
            addrs[i] = get_buf_from_mv(in_what, &mv);
          }
          fn_ptr->sdx4df(what->buf, what->stride, addrs, in_what->stride, sads);
          for (int i = 0; i < 4; ++i) {
            if (sads[i] < best_sad) {
              const MV mv = { static_cast<int16_t>(fcenter_mv.row + r),
                              static_cast<int16_t>(fcenter_mv.col + c + i) };
              const unsigned int sad =
                  sads[i] + mvsad_err_cost(x, &mv, ref_mv, sad_per_bit);
              if (sad < best_sad) {
                best_sad = sad;
                *best_mv = mv;
              }
            }
          }
        } else {
          for (int i = 0; i < end_col - c; ++i) {
            const MV mv = { static_cast<int16_t>(fcenter_mv.row + r),
                            static_cast<int16_t>(fcenter_mv.col + c + i) };
            unsigned int sad =
                fn_ptr->sdf(what->buf, what->stride,
                            get_buf_from_mv(in_what, &mv), in_what->stride);
            if (sad < best_sad) {
              sad += mvsad_err_cost(x, &mv, ref_mv, sad_per_bit);
              if (sad < best_sad) {
                best_sad = sad;
                *best_mv = mv;
              }
            }
          }
        }
      }
    }
  }
  return static_cast<int>(best_sad);
}

class MeshSearchTest : public ::testing::Test {
 protected:
  void SetUp() override {
    fixture_.reset(new MockMbFixture());
    cpi_.reset(new VP9_COMP());
    fixture_->x.mvcost = nullptr;
    fixture_->x.errorperbit = 0;

    cpi_->sf.mv.use_downsampled_sad = 0;
    vp9_init_dsmotion_compensation(&cpi_->ss_cfg, MockSadState::kPreStride);

    vp9_variance_fn_ptr_t &vfp = cpi_->fn_ptr[BLOCK_16X16];
    vfp.sdf = MockMeshSdf;
    vfp.sdsf = MockSdf;
    vfp.sdx4df = MockMeshSdx4df;
    vfp.sdsx4df = MockSdx4df;
    vfp.vf = MockMeshVf;

    std::memset(&ref_vfp_, 0, sizeof(ref_vfp_));
    ref_vfp_.sdf = MockSdf;
    ref_vfp_.sdx4df = MockSdx4df;
    ref_vfp_.vf = MockMeshVf;

    g_mesh_sdf_calls = 0;
    g_check_mesh_bounds = false;
  }

  void TearDown() override {
    g_check_mesh_bounds = false;
    cpi_.reset();
    fixture_.reset();
  }

  MockMbFixture &f() { return *fixture_; }
  const vp9_variance_fn_ptr_t &ref_vfp() const { return ref_vfp_; }

  void SetMeshPattern(int range, int step) {
    cpi_->sf.mesh_patterns[0] = { range, step };
    cpi_->sf.mesh_patterns[1] = { 0, 1 };
    cpi_->sf.mesh_patterns[2] = { 0, 1 };
    cpi_->sf.mesh_patterns[3] = { 0, 1 };
  }

  void RunMesh(MV mvp_full, const MV &ref_mv, int sadpb, MV *out_mv) {
    f().sad.sdx4df_calls = 0;
    g_mesh_sdf_calls = 0;
    g_mesh_limits = f().x.mv_limits;
    g_check_mesh_bounds = true;
    vp9_full_pixel_search(cpi_.get(), &f().x, BLOCK_16X16, &mvp_full,
                          MAX_MVSEARCH_STEPS, MESH, sadpb, nullptr, &ref_mv,
                          out_mv, INT_MAX, 0);
    g_check_mesh_bounds = false;
  }

 private:
  std::unique_ptr<MockMbFixture> fixture_;
  std::unique_ptr<VP9_COMP> cpi_;
  vp9_variance_fn_ptr_t ref_vfp_;
};

TEST_F(MeshSearchTest, StepGreaterThanOneColumnRemainders) {
  MockMbFixture &fix = f();
  const MV ref_mv = { 0, 0 };
  SetMeshPattern(7, 2);

  for (int rem = 0; rem < 4; ++rem) {
    for (int c = -8; c <= 8; ++c) fix.SetGridSad(0, c, 400);
    fix.SetGridSad(0, 0, 10000);
    fix.SetMvLimits(-6, 2 * rem, 0, 0);
    // Out-of-bounds candidate must never be selected or probed.
    fix.SetGridSad(0, 2 * rem + 2, 1);

    const MV expected_winner = { 0, static_cast<int16_t>(rem == 0 ? -2
                                                                  : 2 * rem) };
    fix.SetGridSad(expected_winner.row, expected_winner.col, 50);

    MV got_mv = { 0, 0 };
    RunMesh({ 0, 0 }, ref_mv, 64, &got_mv);
    EXPECT_EQ(got_mv.row, expected_winner.row) << "rem=" << rem;
    EXPECT_EQ(got_mv.col, expected_winner.col) << "rem=" << rem;
    EXPECT_EQ(fix.sad.sdx4df_calls, 1) << "rem=" << rem;
    // 1 initial fcenter_mv sdf in pass 0 + rem tail sdfs (range == MIN_RANGE so
    // pass 1 does not run).
    EXPECT_EQ(g_mesh_sdf_calls, 1 + rem) << "rem=" << rem;
  }
}

TEST_F(MeshSearchTest, StepOneLegacyEndColParity) {
  MockMbFixture &fix = f();
  const MV ref_mv = { 0, 0 };
  SetMeshPattern(7, 1);

  for (int col_max = 1; col_max <= 4; ++col_max) {
    for (int c = -4; c <= 6; ++c) fix.SetGridSad(0, c, 400);
    fix.SetGridSad(0, 0, 10000);
    fix.SetMvLimits(-2, col_max, 0, 0);

    const int count = col_max - (-2) + 1;
    const bool checks_end_col = (count % 4) == 0;
    if (checks_end_col) {
      fix.SetGridSad(0, col_max, 50);
    } else {
      fix.SetGridSad(0, col_max - 1, 80);
      // Skipped by legacy tail_end_col = end_col - 1.
      fix.SetGridSad(0, col_max, 10);
    }

    MV got_mv = { 0, 0 };
    RunMesh({ 0, 0 }, ref_mv, 64, &got_mv);
    EXPECT_EQ(got_mv.row, 0) << "col_max=" << col_max;
    EXPECT_EQ(got_mv.col, checks_end_col ? col_max : col_max - 1)
        << "col_max=" << col_max;
    EXPECT_EQ(fix.sad.sdx4df_calls, 1) << "col_max=" << col_max;
    EXPECT_EQ(g_mesh_sdf_calls, 1 + (checks_end_col ? 0 : count - 5))
        << "col_max=" << col_max;
  }
}

TEST_F(MeshSearchTest, StrictLessTieBreakAcrossLanesAndTail) {
  MockMbFixture &fix = f();
  const MV ref_mv = { 0, 0 };
  SetMeshPattern(7, 2);
  fix.SetMvLimits(-4, 4, 0, 0);

  // Case 1: equal total cost between sdx4df lane 1 (-2) and lane 3 (2) and
  // tail (4). Make component costs equal so MV cost is identical across all 3.
  fix.x.nmvsadcost[1][-2] = fix.x.nmvsadcost[1][2];
  fix.x.nmvsadcost[1][4] = fix.x.nmvsadcost[1][2];
  for (int c = -4; c <= 4; ++c) fix.SetGridSad(0, c, 400);
  fix.SetGridSad(0, 0, 10000);
  fix.SetGridSad(0, -2, 100);
  fix.SetGridSad(0, 2, 100);
  fix.SetGridSad(0, 4, 100);

  MV got_mv = { 0, 0 };
  RunMesh({ 0, 0 }, ref_mv, 64, &got_mv);
  EXPECT_EQ(got_mv.row, 0);
  EXPECT_EQ(got_mv.col, -2);

  // Case 2: tail strictly 1 less beats earlier lanes.
  fix.SetGridSad(0, 4, 99);
  RunMesh({ 0, 0 }, ref_mv, 64, &got_mv);
  EXPECT_EQ(got_mv.row, 0);
  EXPECT_EQ(got_mv.col, 4);

  // Case 3: fcenter_mv tying with best candidate is not replaced.
  fix.x.nmvjointsadcost[0] = 0;
  const int lane_mv_cost =
      ((fix.x.nmvjointsadcost[1] + fix.x.nmvsadcost[1][-2]) * 64 +
       (1 << (VP9_PROB_COST_SHIFT - 1))) >>
      VP9_PROB_COST_SHIFT;
  fix.SetGridSad(0, 0, static_cast<unsigned int>(100 + lane_mv_cost));
  fix.SetGridSad(0, -2, 100);
  fix.SetGridSad(0, 2, 100);
  fix.SetGridSad(0, 4, 400);
  RunMesh({ 0, 0 }, ref_mv, 64, &got_mv);
  EXPECT_EQ(got_mv.row, 0);
  EXPECT_EQ(got_mv.col, 0);
}

TEST_F(MeshSearchTest, TightMvLimitsClippingAndCenterClamping) {
  MockMbFixture &fix = f();
  const MV ref_mv = { 0, 0 };
  SetMeshPattern(7, 2);
  fix.SetMvLimits(-3, 2, -4, 5);
  for (int r = -10; r <= 10; ++r) {
    for (int c = -10; c <= 10; ++c) fix.SetGridSad(r, c, 400);
  }
  // mvp_full (12, -10) clamps to (5, -3). With range=7, step=2,
  // end_row = VPXMIN(7, 5 - 5) = 0 and end_col = VPXMIN(7, 2 - (-3)) = 5 < 7,
  // so rows {-2, 0, 2, 4} and cols {-3, -1, 1} are visited. Put winner at
  // (0, 1) and OOB traps (inside range, outside mv_limits) at (0, 3) and
  // (6, 1).
  fix.SetGridSad(5, -3, 10000);
  fix.SetGridSad(0, 1, 50);
  fix.SetGridSad(0, 3, 1);
  fix.SetGridSad(6, 1, 1);

  MV got_mv = { 0, 0 };
  RunMesh({ 12, -10 }, ref_mv, 64, &got_mv);
  EXPECT_EQ(got_mv.row, 0);
  EXPECT_EQ(got_mv.col, 1);
}

TEST_F(MeshSearchTest, RandomizedDifferentialMatchesReference) {
  MockMbFixture &fix = f();
  uint64_t rng = 0x9e3779b9u;
  auto next_u32 = [&rng]() -> uint32_t {
    rng = (rng * 1664525ULL + 1013904223ULL) & 0xffffffffULL;
    return static_cast<uint32_t>(rng);
  };
  auto next_range = [&next_u32](int lo, int hi) -> int {
    return lo +
           static_cast<int>(next_u32() % static_cast<uint32_t>(hi - lo + 1));
  };

  for (int trial = 0; trial < 100; ++trial) {
    fix.x.nmvjointsadcost[0] = next_range(0, 700);
    const int nonzero_joint = next_range(0, 700);
    fix.x.nmvjointsadcost[1] = nonzero_joint;
    fix.x.nmvjointsadcost[2] = nonzero_joint;
    fix.x.nmvjointsadcost[3] = nonzero_joint;
    for (int i = -160; i <= 160; ++i) {
      fix.x.nmvsadcost[0][i] = next_range(0, 600);
      fix.x.nmvsadcost[1][i] = next_range(0, 600);
    }
    for (int r = -20; r <= 20; ++r) {
      for (int c = -20; c <= 20; ++c) {
        fix.SetGridSad(r, c, static_cast<unsigned int>(next_range(1, 400)));
      }
    }

    const int step = next_range(1, 4);
    const int min_k = (7 + step - 1) / step;
    const int range = step * next_range(min_k, min_k + 2);
    SetMeshPattern(range, step);

    MV mvp_full = { static_cast<int16_t>(next_range(-4, 4)),
                    static_cast<int16_t>(next_range(-4, 4)) };
    const MV ref_mv = { static_cast<int16_t>(next_range(-6, 6) * 8),
                        static_cast<int16_t>(next_range(-6, 6) * 8) };
    const int sadpb = next_range(0, 256);
    const int rmin = next_range(-10, mvp_full.row);
    const int rmax = next_range(mvp_full.row, 10);
    const int cmin = next_range(-10, mvp_full.col);
    const int cmax = next_range(mvp_full.col, 10);
    fix.SetMvLimits(cmin, cmax, rmin, rmax);
    // Keep mvp_full high so vp9_full_pixel_search always adopts any move.
    fix.SetGridSad(mvp_full.row, mvp_full.col, 10000);

    MV got_mv = { 0, 0 };
    RunMesh(mvp_full, ref_mv, sadpb, &got_mv);

    MV exp_mv = { 0, 0 };
    MV f_ref_mv = { static_cast<int16_t>(ref_mv.row >> 3),
                    static_cast<int16_t>(ref_mv.col >> 3) };
    ReferenceExhaustiveMeshSearch(&fix.x, &f_ref_mv, &exp_mv, range, step,
                                  sadpb, &ref_vfp(), &mvp_full);

    ASSERT_EQ(got_mv.row, exp_mv.row) << "mesh trial=" << trial;
    ASSERT_EQ(got_mv.col, exp_mv.col) << "mesh trial=" << trial;
  }
}

struct SubpelProbe {
  int row;
  int col;
  bool operator==(const SubpelProbe &other) const {
    return row == other.row && col == other.col;
  }
};

struct MockSubpelState {
  static constexpr int kPreStride = 128;
  static constexpr int kPreRows = 128;
  static constexpr int kCenter = 64;
  static constexpr int kOrigin = kCenter * kPreStride + kCenter;
  static constexpr int kSubRange = 64;
  static constexpr int kSubSize = 2 * kSubRange + 1;

  uint8_t src_buf[16 * 16];
  uint8_t pre_buf[kPreRows * kPreStride];
  uint8_t *origin_ptr;
  unsigned int grid[kSubSize][kSubSize];
  std::vector<SubpelProbe> probes;
  int convolve_calls;
  int svaf_calls;
  int last_svaf_xoff;
  int last_svaf_yoff;
  const uint8_t *last_svaf_second_pred;
  int last_convolve_r;
  int last_convolve_c;
  bool has_last_convolve;
};

MockSubpelState *g_mock_subpel = nullptr;

unsigned int LookupSubpelGrid(int r_q3, int c_q3) {
  if (g_mock_subpel == nullptr) {
    ADD_FAILURE() << "g_mock_subpel is null";
    return 0u;
  }
  if (r_q3 < -MockSubpelState::kSubRange || r_q3 > MockSubpelState::kSubRange ||
      c_q3 < -MockSubpelState::kSubRange || c_q3 > MockSubpelState::kSubRange) {
    ADD_FAILURE() << "Out-of-bounds subpel lookup: (" << r_q3 << ", " << c_q3
                  << ")";
    return 0u;
  }
  g_mock_subpel->probes.push_back({ r_q3, c_q3 });
  return g_mock_subpel->grid[MockSubpelState::kSubRange + r_q3]
                            [MockSubpelState::kSubRange + c_q3];
}

void PreBufOffsetToPel(const uint8_t *ptr, int *int_r, int *int_c) {
  if (g_mock_subpel == nullptr) {
    ADD_FAILURE() << "g_mock_subpel is null";
    *int_r = 0;
    *int_c = 0;
    return;
  }
  const std::ptrdiff_t off = ptr - g_mock_subpel->pre_buf;
  if (off < 0 ||
      off >= MockSubpelState::kPreRows * MockSubpelState::kPreStride) {
    ADD_FAILURE() << "Out-of-bounds pre_buf pointer offset=" << off;
    *int_r = 0;
    *int_c = 0;
    return;
  }
  *int_r = static_cast<int>(off / MockSubpelState::kPreStride) -
           MockSubpelState::kCenter;
  *int_c = static_cast<int>(off % MockSubpelState::kPreStride) -
           MockSubpelState::kCenter;
}

void MockSubpelConvolve(const uint8_t *src, ptrdiff_t src_stride, uint8_t *dst,
                        ptrdiff_t dst_stride, const InterpKernel *filter,
                        int x0_q4, int x_step_q4, int y0_q4, int y_step_q4,
                        int w, int h) {
  (void)src_stride;
  (void)filter;
  (void)x_step_q4;
  (void)y_step_q4;
  if (g_mock_subpel == nullptr) {
    ADD_FAILURE() << "g_mock_subpel is null";
    return;
  }
  int int_r = 0;
  int int_c = 0;
  PreBufOffsetToPel(src, &int_r, &int_c);
  ++g_mock_subpel->convolve_calls;
  g_mock_subpel->last_convolve_r = int_r * 8 + (y0_q4 >> 1);
  g_mock_subpel->last_convolve_c = int_c * 8 + (x0_q4 >> 1);
  g_mock_subpel->has_last_convolve = true;
  for (int row = 0; row < h; ++row) {
    std::memset(dst + row * dst_stride, 0, static_cast<size_t>(w));
  }
}

unsigned int MockSubpelVf(const uint8_t *src_ptr, int src_stride,
                          const uint8_t *ref_ptr, int ref_stride,
                          unsigned int *sse) {
  (void)src_stride;
  (void)ref_ptr;
  (void)ref_stride;
  int r_q3 = 0;
  int c_q3 = 0;
  if (g_mock_subpel != nullptr && g_mock_subpel->has_last_convolve) {
    r_q3 = g_mock_subpel->last_convolve_r;
    c_q3 = g_mock_subpel->last_convolve_c;
    g_mock_subpel->has_last_convolve = false;
  } else {
    int int_r = 0;
    int int_c = 0;
    PreBufOffsetToPel(src_ptr, &int_r, &int_c);
    r_q3 = int_r * 8;
    c_q3 = int_c * 8;
  }
  const unsigned int err = LookupSubpelGrid(r_q3, c_q3);
  *sse = err;
  return err;
}

unsigned int MockSubpelSvf(const uint8_t *src_ptr, int src_stride, int x_offset,
                           int y_offset, const uint8_t *ref_ptr, int ref_stride,
                           unsigned int *sse) {
  (void)src_stride;
  (void)ref_ptr;
  (void)ref_stride;
  int int_r = 0;
  int int_c = 0;
  PreBufOffsetToPel(src_ptr, &int_r, &int_c);
  const unsigned int err =
      LookupSubpelGrid(int_r * 8 + y_offset, int_c * 8 + x_offset);
  *sse = err;
  return err;
}

unsigned int MockSubpelSvaf(const uint8_t *src_ptr, int src_stride,
                            int x_offset, int y_offset, const uint8_t *ref_ptr,
                            int ref_stride, unsigned int *sse,
                            const uint8_t *second_pred) {
  if (g_mock_subpel != nullptr) {
    EXPECT_FALSE(g_mock_subpel->has_last_convolve);
    ++g_mock_subpel->svaf_calls;
    g_mock_subpel->last_svaf_xoff = x_offset;
    g_mock_subpel->last_svaf_yoff = y_offset;
    g_mock_subpel->last_svaf_second_pred = second_pred;
  }
  return MockSubpelSvf(src_ptr, src_stride, x_offset, y_offset, ref_ptr,
                       ref_stride, sse);
}

struct MockSubpelFixture {
  MockSubpelState state;
  MACROBLOCK x;
  YV12_BUFFER_CONFIG cur_buf;
  struct scale_factors sf;
  vp9_variance_fn_ptr_t vfp;
  int cost_r[2 * MV_MAX];
  int cost_c[2 * MV_MAX];
  int *mvcost[2];
  int mvjcost[MV_JOINTS];

  MockSubpelFixture() : state() {
    std::memset(&x, 0, sizeof(x));
    std::memset(&cur_buf, 0, sizeof(cur_buf));
    std::memset(&sf, 0, sizeof(sf));
    std::memset(&vfp, 0, sizeof(vfp));
    std::memset(cost_r, 0, sizeof(cost_r));
    std::memset(cost_c, 0, sizeof(cost_c));
    std::memset(mvjcost, 0, sizeof(mvjcost));
    mvcost[0] = &cost_r[MV_MAX];
    mvcost[1] = &cost_c[MV_MAX];

    for (auto &row : state.grid) {
      for (unsigned int &cell : row) cell = 10000u;
    }
    state.origin_ptr = &state.pre_buf[MockSubpelState::kOrigin];

    x.plane[0].src.buf = state.src_buf;
    x.plane[0].src.stride = 16;
    x.e_mbd.plane[0].pre[0].buf = state.origin_ptr;
    x.e_mbd.plane[0].pre[0].stride = MockSubpelState::kPreStride;
    x.e_mbd.cur_buf = &cur_buf;
    x.mv_limits.col_min = -32;
    x.mv_limits.col_max = 32;
    x.mv_limits.row_min = -32;
    x.mv_limits.row_max = 32;

#if CONFIG_VP9_HIGHBITDEPTH
    vp9_setup_scale_factors_for_frame(&sf, 64, 64, 64, 64, 0);
#else
    vp9_setup_scale_factors_for_frame(&sf, 64, 64, 64, 64);
#endif
    for (int hx = 0; hx < 2; ++hx) {
      for (int vy = 0; vy < 2; ++vy) {
        sf.predict[hx][vy][0] = MockSubpelConvolve;
      }
    }
    x.me_sf = &sf;

    vfp.vf = MockSubpelVf;
    vfp.svf = MockSubpelSvf;
    vfp.svaf = MockSubpelSvaf;
    g_mock_subpel = &state;
  }

  ~MockSubpelFixture() {
    if (g_mock_subpel == &state) g_mock_subpel = nullptr;
  }

  void SetErr(int r_q3, int c_q3, unsigned int err) {
    state.grid[MockSubpelState::kSubRange + r_q3]
              [MockSubpelState::kSubRange + c_q3] = err;
  }

  uint32_t RunSubpelTree(MV *bestmv, const MV *ref_mv, int iters_per_step,
                         int use_accurate_subpel_search, uint32_t *distortion,
                         uint32_t *sse1, const uint8_t *second_pred = nullptr) {
    state.probes.clear();
    state.convolve_calls = 0;
    state.svaf_calls = 0;
    state.last_svaf_xoff = -1;
    state.last_svaf_yoff = -1;
    state.last_svaf_second_pred = nullptr;
    state.has_last_convolve = false;
    return vp9_find_best_sub_pixel_tree(
        &x, bestmv, ref_mv, /*allow_hp=*/1, /*error_per_bit=*/0, &vfp,
        /*forced_stop=*/2, iters_per_step, /*cost_list=*/nullptr, mvjcost,
        mvcost, distortion, sse1, second_pred, /*w=*/8, /*h=*/8,
        use_accurate_subpel_search);
  }
};

class MotionVectorSubPelTest : public ::testing::Test {
 protected:
  void SetUp() override { fixture_.reset(new MockSubpelFixture()); }

  void TearDown() override { fixture_.reset(); }

  MockSubpelFixture &f() { return *fixture_; }

 private:
  std::unique_ptr<MockSubpelFixture> fixture_;
};

TEST_F(MotionVectorSubPelTest, ItersPerStepZeroOneTwoOrthoStep) {
  MockSubpelFixture &fix = f();
  const MV ref = { 0, 0 };

  for (int accurate :
       { static_cast<int>(USE_2_TAPS), static_cast<int>(USE_4_TAPS) }) {
    // Subcase 1: best_idx == 1 (0, +4) wins first level; kr flips from -4
    // to +4 so second-level probes (+4, +4), (0, +8), (+4, +8).
    fix.SetErr(0, 0, 1000);
    fix.SetErr(0, -4, 900);
    fix.SetErr(0, 4, 500);
    fix.SetErr(-4, 0, 800);
    fix.SetErr(4, 0, 900);
    fix.SetErr(-4, 4, 600);
    fix.SetErr(4, 4, 480);
    fix.SetErr(0, 8, 450);
    fix.SetErr(4, 8, 400);

    for (int iters : { 0, 1, 2 }) {
      MV best = { 0, 0 };
      uint32_t dist = 0;
      uint32_t sse = 0;
      const uint32_t err =
          fix.RunSubpelTree(&best, &ref, iters, accurate, &dist, &sse);
      std::vector<SubpelProbe> expected = { { 0, 0 },  { 0, -4 }, { 0, 4 },
                                            { -4, 0 }, { 4, 0 },  { -4, 4 } };
      if (iters == 0) {
        EXPECT_EQ(err, 500u);
        EXPECT_EQ(best.row, 0);
        EXPECT_EQ(best.col, 4);
      } else if (iters == 1) {
        expected.push_back({ 4, 4 });
        EXPECT_EQ(err, 480u);
        EXPECT_EQ(best.row, 4);
        EXPECT_EQ(best.col, 4);
      } else {
        expected.push_back({ 4, 4 });
        expected.push_back({ 0, 8 });
        expected.push_back({ 4, 8 });
        EXPECT_EQ(err, 400u);
        EXPECT_EQ(best.row, 4);
        EXPECT_EQ(best.col, 8);
      }
      EXPECT_EQ(dist, err);
      EXPECT_EQ(sse, err);
      EXPECT_EQ(fix.state.probes, expected)
          << "accurate=" << accurate << " iters=" << iters;
    }

    // Subcase 2: best_idx == 2 (-4, 0) wins first level; kc flips from -4
    // to +4 so move_h branch probes (-4, +4) for iters == 1.
    fix.SetErr(0, 0, 1000);
    fix.SetErr(0, -4, 800);
    fix.SetErr(0, 4, 900);
    fix.SetErr(-4, 0, 500);
    fix.SetErr(4, 0, 900);
    fix.SetErr(-4, -4, 600);
    fix.SetErr(-4, 4, 470);
    fix.SetErr(-8, 0, 450);
    fix.SetErr(-8, 4, 420);

    for (int iters : { 1, 2 }) {
      MV best = { 0, 0 };
      uint32_t dist = 0;
      uint32_t sse = 0;
      const uint32_t err =
          fix.RunSubpelTree(&best, &ref, iters, accurate, &dist, &sse);
      std::vector<SubpelProbe> expected = { { 0, 0 },  { 0, -4 }, { 0, 4 },
                                            { -4, 0 }, { 4, 0 },  { -4, -4 } };
      if (iters == 1) {
        expected.push_back({ -4, 4 });
        EXPECT_EQ(err, 470u);
        EXPECT_EQ(best.row, -4);
        EXPECT_EQ(best.col, 4);
      } else {
        expected.push_back({ -8, 0 });
        expected.push_back({ -4, 4 });
        expected.push_back({ -8, 4 });
        EXPECT_EQ(err, 420u);
        EXPECT_EQ(best.row, -8);
        EXPECT_EQ(best.col, 4);
      }
      EXPECT_EQ(fix.state.probes, expected)
          << "move_h accurate=" << accurate << " iters=" << iters;
    }
  }
}

TEST_F(MotionVectorSubPelTest, DiagonalFirstStepItersOneVsTwo) {
  MockSubpelFixture &fix = f();
  const MV ref = { 0, 0 };
  fix.SetErr(0, 0, 1000);
  fix.SetErr(0, -4, 900);
  fix.SetErr(0, 4, 800);
  fix.SetErr(-4, 0, 900);
  fix.SetErr(4, 0, 700);
  fix.SetErr(4, 4, 500);  // best_idx == 4
  fix.SetErr(8, 4, 520);
  fix.SetErr(4, 8, 450);
  fix.SetErr(8, 8, 350);

  for (int accurate :
       { static_cast<int>(USE_2_TAPS), static_cast<int>(USE_4_TAPS) }) {
    // iters_per_step == 1 with diagonal first step performs 0 second-level
    // probes.
    MV best1 = { 0, 0 };
    uint32_t dist1 = 0;
    uint32_t sse1 = 0;
    EXPECT_EQ(fix.RunSubpelTree(&best1, &ref, /*iters_per_step=*/1, accurate,
                                &dist1, &sse1),
              500u);
    EXPECT_EQ(best1.row, 4);
    EXPECT_EQ(best1.col, 4);
    const std::vector<SubpelProbe> expected1 = {
      { 0, 0 }, { 0, -4 }, { 0, 4 }, { -4, 0 }, { 4, 0 }, { 4, 4 }
    };
    EXPECT_EQ(fix.state.probes, expected1) << "accurate=" << accurate;

    // iters_per_step == 2 probes all 3 second-level candidates.
    MV best2 = { 0, 0 };
    uint32_t dist2 = 0;
    uint32_t sse2 = 0;
    EXPECT_EQ(fix.RunSubpelTree(&best2, &ref, /*iters_per_step=*/2, accurate,
                                &dist2, &sse2),
              350u);
    EXPECT_EQ(best2.row, 8);
    EXPECT_EQ(best2.col, 8);
    const std::vector<SubpelProbe> expected2 = {
      { 0, 0 }, { 0, -4 }, { 0, 4 }, { -4, 0 }, { 4, 0 },
      { 4, 4 }, { 8, 4 },  { 4, 8 }, { 8, 8 }
    };
    EXPECT_EQ(fix.state.probes, expected2) << "accurate=" << accurate;
  }
}

TEST_F(MotionVectorSubPelTest, SecondLevelEarlyExitWhenOrthoDoesNotImprove) {
  MockSubpelFixture &fix = f();
  const MV ref = { 0, 0 };

  for (int accurate :
       { static_cast<int>(USE_2_TAPS), static_cast<int>(USE_4_TAPS) }) {
    // Orthogonal first step (0, +4) wins; neither (+4, +4) nor (0, +8) beats
    // 500, so (+4, +8) with err=1 must NOT be probed.
    fix.SetErr(0, 0, 1000);
    fix.SetErr(0, -4, 900);
    fix.SetErr(0, 4, 500);
    fix.SetErr(-4, 0, 800);
    fix.SetErr(4, 0, 900);
    fix.SetErr(-4, 4, 600);
    fix.SetErr(4, 4, 500);  // tie: does not improve (strict <)
    fix.SetErr(0, 8, 550);
    fix.SetErr(4, 8, 1);

    MV best_ortho = { 0, 0 };
    uint32_t dist = 0;
    uint32_t sse = 0;
    EXPECT_EQ(fix.RunSubpelTree(&best_ortho, &ref, /*iters_per_step=*/2,
                                accurate, &dist, &sse),
              500u);
    EXPECT_EQ(best_ortho.row, 0);
    EXPECT_EQ(best_ortho.col, 4);
    const std::vector<SubpelProbe> expected_ortho = { { 0, 0 }, { 0, -4 },
                                                      { 0, 4 }, { -4, 0 },
                                                      { 4, 0 }, { -4, 4 },
                                                      { 4, 4 }, { 0, 8 } };
    EXPECT_EQ(fix.state.probes, expected_ortho) << "accurate=" << accurate;

    // Diagonal first step (+4, +4) wins; neither (+8, +4) nor (+4, +8) beats
    // 500, so (+8, +8) with err=1 must NOT be probed.
    fix.SetErr(0, 4, 800);
    fix.SetErr(4, 0, 700);
    fix.SetErr(4, 4, 500);
    fix.SetErr(8, 4, 510);
    fix.SetErr(4, 8, 500);  // tie: does not improve (strict <)
    fix.SetErr(8, 8, 1);

    MV best_diag = { 0, 0 };
    EXPECT_EQ(fix.RunSubpelTree(&best_diag, &ref, /*iters_per_step=*/2,
                                accurate, &dist, &sse),
              500u);
    EXPECT_EQ(best_diag.row, 4);
    EXPECT_EQ(best_diag.col, 4);
    const std::vector<SubpelProbe> expected_diag = { { 0, 0 }, { 0, -4 },
                                                     { 0, 4 }, { -4, 0 },
                                                     { 4, 0 }, { 4, 4 },
                                                     { 8, 4 }, { 4, 8 } };
    EXPECT_EQ(fix.state.probes, expected_diag) << "accurate=" << accurate;
  }
}

TEST_F(MotionVectorSubPelTest, ZeroOffsetAccurateSkipsConvolveAndUsesSvaf) {
  MockSubpelFixture &fix = f();
  const MV ref = { 0, 0 };
  DECLARE_ALIGNED(32, uint8_t, second_pred[8 * 8]) = {};

  // Start at (0, -1) in full pel (0, -8) Q3. Force one right step to (0, -4),
  // so second-level step probes (br0, bc0 + 4) = (0, 0) Q3 where both
  // subpel_x and subpel_y are zero and MockSubpelConvolve must be skipped.
  fix.SetErr(0, -8, 1000);
  fix.SetErr(0, -12, 950);
  fix.SetErr(0, -4, 600);
  fix.SetErr(-4, -8, 950);
  fix.SetErr(4, -8, 900);
  fix.SetErr(4, -4, 700);
  fix.SetErr(0, 0, 200);  // integer site (0, 0): unscaled path skips convolve

  MV best = { 0, -1 };
  uint32_t dist = 0;
  uint32_t sse = 0;
  EXPECT_EQ(fix.RunSubpelTree(&best, &ref, /*iters_per_step=*/2, USE_4_TAPS,
                              &dist, &sse, second_pred),
            200u);
  EXPECT_EQ(best.row, 0);
  EXPECT_EQ(best.col, 0);
  EXPECT_EQ(dist, 200u);
  EXPECT_EQ(sse, 200u);
  // Center (0,-8) skips convolve via setup_center_error and (0,0) skips
  // convolve via the unscaled integer fast path in accurate_sub_pel_search;
  // only those 2 UMV-padded integer sites call svaf(0, 0). The remaining 7
  // fractional probes call MockSubpelConvolve + comp_avg_pred + vf.
  EXPECT_EQ(fix.state.svaf_calls, 2);
  EXPECT_EQ(fix.state.convolve_calls, 7);
  EXPECT_EQ(fix.state.last_svaf_xoff, 0);
  EXPECT_EQ(fix.state.last_svaf_yoff, 0);
  EXPECT_EQ(fix.state.last_svaf_second_pred, second_pred);
}

TEST_F(MotionVectorSubPelTest, UnscaledAccurateMatchesBuildInterPredictor) {
  uint64_t rng = 0x51a7b3c9e1234567ULL;
  constexpr int kStride = 128;
  constexpr int kRefRows = 128;
  constexpr int kPad = 32;
  DECLARE_ALIGNED(32, uint8_t, src[64 * kStride]);
  std::vector<uint8_t> ref_buf(kStride * kRefRows);
  DECLARE_ALIGNED(32, uint8_t, second_pred[64 * 64]);
  for (uint8_t &v : src) v = static_cast<uint8_t>(NextU32(&rng) & 0xff);
  for (uint8_t &v : ref_buf) v = static_cast<uint8_t>(NextU32(&rng) & 0xff);
  for (uint8_t &v : second_pred) v = static_cast<uint8_t>(NextU32(&rng) & 0xff);

  MACROBLOCK x;
  YV12_BUFFER_CONFIG cur_buf;
  struct scale_factors sf;
  vp9_variance_fn_ptr_t vfp;
  int cost_r[2 * MV_MAX];
  int cost_c[2 * MV_MAX];
  int *mvcost[2] = { &cost_r[MV_MAX], &cost_c[MV_MAX] };
  int mvjcost[MV_JOINTS] = { 120, 240, 240, 360 };
  std::memset(&x, 0, sizeof(x));
  std::memset(&cur_buf, 0, sizeof(cur_buf));
  std::memset(&vfp, 0, sizeof(vfp));
  for (int i = 0; i < 2 * MV_MAX; ++i) {
    const int d = std::abs(i - MV_MAX);
    cost_r[i] = d * 15;
    cost_c[i] = d * 17;
  }

  x.plane[0].src.buf = src;
  x.plane[0].src.stride = kStride;
  x.e_mbd.plane[0].pre[0].buf = ref_buf.data() + kPad * kStride + kPad;
  x.e_mbd.plane[0].pre[0].stride = kStride;
  x.e_mbd.cur_buf = &cur_buf;
  x.mv_limits.col_min = -4;
  x.mv_limits.col_max = 4;
  x.mv_limits.row_min = -4;
  x.mv_limits.row_max = 4;
#if CONFIG_VP9_HIGHBITDEPTH
  vp9_setup_scale_factors_for_frame(&sf, 128, 128, 128, 128, 0);
#else
  vp9_setup_scale_factors_for_frame(&sf, 128, 128, 128, 128);
#endif
  x.me_sf = &sf;

  const MV start_mvs[] = { { -1, -2 }, { 0, 0 }, { 1, 2 } };
  const MV ref_mv = { -3, 5 };
  const int kBlockSizes[] = { 8, 64 };
  for (const int bs : kBlockSizes) {
    if (bs == 8) {
      vfp.vf = vpx_variance8x8;
      vfp.svf = vpx_sub_pixel_variance8x8;
      vfp.svaf = vpx_sub_pixel_avg_variance8x8;
    } else {
      vfp.vf = vpx_variance64x64;
      vfp.svf = vpx_sub_pixel_variance64x64;
      vfp.svaf = vpx_sub_pixel_avg_variance64x64;
    }
    for (const MV &start : start_mvs) {
      for (int use_comp = 0; use_comp < 2; ++use_comp) {
        const uint8_t *sec = use_comp ? second_pred : nullptr;
        MV actual_mv = start;
        uint32_t actual_dist = 0;
        uint32_t actual_sse = 0;
        const uint32_t actual_err = vp9_find_best_sub_pixel_tree(
            &x, &actual_mv, &ref_mv, /*allow_hp=*/1, /*error_per_bit=*/64, &vfp,
            /*forced_stop=*/0, /*iters_per_step=*/2,
            /*cost_list=*/nullptr, mvjcost, mvcost, &actual_dist, &actual_sse,
            sec, bs, bs, USE_8_TAPS);

        DECLARE_ALIGNED(32, uint8_t, ref_pred[64 * 64]);
        DECLARE_ALIGNED(32, uint8_t, avg_pred[64 * 64]);
        vp9_build_inter_predictor(
            x.e_mbd.plane[0].pre[0].buf, kStride, ref_pred, bs, &actual_mv, &sf,
            bs, bs, 0, vp9_filter_kernels[EIGHTTAP], MV_PRECISION_Q3, 0, 0);
        const uint8_t *eval_ptr = ref_pred;
        if (sec != nullptr) {
          vpx_comp_avg_pred(avg_pred, sec, bs, bs, ref_pred, bs);
          eval_ptr = avg_pred;
        }
        uint32_t expected_sse = 0;
        const uint32_t expected_dist =
            vfp.vf(eval_ptr, bs, src, kStride, &expected_sse);
        const MV diff = { static_cast<int16_t>(actual_mv.row - ref_mv.row),
                          static_cast<int16_t>(actual_mv.col - ref_mv.col) };
        const int mv_cost_val =
            mvjcost[((diff.row != 0) ? 2 : 0) | ((diff.col != 0) ? 1 : 0)] +
            mvcost[0][diff.row] + mvcost[1][diff.col];
        const uint32_t expected_mverr =
            static_cast<uint32_t>(ROUND64_POWER_OF_TWO(
                static_cast<int64_t>(mv_cost_val) * 64,
                RDDIV_BITS + VP9_PROB_COST_SHIFT - RD_EPB_SHIFT + 4));
        EXPECT_EQ(actual_dist, expected_dist) << "bs=" << bs;
        EXPECT_EQ(actual_sse, expected_sse) << "bs=" << bs;
        EXPECT_EQ(actual_err, expected_dist + expected_mverr) << "bs=" << bs;
      }
    }
    for (int use_comp = 0; use_comp < 2; ++use_comp) {
      const uint8_t *sec = use_comp ? second_pred : nullptr;
      DECLARE_ALIGNED(32, uint8_t, int_pred[64 * 64]);
      if (sec != nullptr) {
        vpx_comp_avg_pred(int_pred, sec, bs, bs, x.e_mbd.plane[0].pre[0].buf,
                          kStride);
      } else {
        for (int r = 0; r < bs; ++r) {
          std::memcpy(int_pred + r * bs,
                      x.e_mbd.plane[0].pre[0].buf + r * kStride, bs);
        }
      }
      MV skip_mv = { 0, 0 };
      uint32_t skip_dist = 0;
      uint32_t skip_sse = 0;
      const uint32_t skip_err = vp9_skip_sub_pixel_tree(
          &x, &skip_mv, &ref_mv, /*allow_hp=*/1, /*error_per_bit=*/64, &vfp,
          /*forced_stop=*/0, /*iters_per_step=*/2, /*cost_list=*/nullptr,
          mvjcost, mvcost, &skip_dist, &skip_sse, sec, bs, bs, USE_8_TAPS);
      uint32_t skip_exp_sse = 0;
      const uint32_t skip_exp_dist =
          vfp.vf(int_pred, bs, src, kStride, &skip_exp_sse);
      const uint32_t skip_exp_mverr =
          static_cast<uint32_t>(ROUND64_POWER_OF_TWO(
              static_cast<int64_t>(mvjcost[3] + mvcost[0][-ref_mv.row] +
                                   mvcost[1][-ref_mv.col]) *
                  64,
              RDDIV_BITS + VP9_PROB_COST_SHIFT - RD_EPB_SHIFT + 4));
      EXPECT_EQ(skip_dist, skip_exp_dist) << "skip bs=" << bs;
      EXPECT_EQ(skip_sse, skip_exp_sse) << "skip bs=" << bs;
      EXPECT_EQ(skip_err, skip_exp_dist + skip_exp_mverr) << "skip bs=" << bs;

      x.plane[0].src.buf = int_pred;
      x.plane[0].src.stride = bs;
      MV int_mv = { 0, -1 };
      uint32_t int_dist = 1u;
      uint32_t int_sse = 1u;
      const MV zero_ref = { 0, 0 };
      const uint32_t int_err = vp9_find_best_sub_pixel_tree(
          &x, &int_mv, &zero_ref, /*allow_hp=*/1, /*error_per_bit=*/0, &vfp,
          /*forced_stop=*/2, /*iters_per_step=*/2, /*cost_list=*/nullptr,
          mvjcost, mvcost, &int_dist, &int_sse, sec, bs, bs, USE_8_TAPS);
      EXPECT_EQ(int_mv.row, 0) << "int bs=" << bs;
      EXPECT_EQ(int_mv.col, 0) << "int bs=" << bs;
      EXPECT_EQ(int_dist, 0u) << "int bs=" << bs;
      EXPECT_EQ(int_sse, 0u) << "int bs=" << bs;
      EXPECT_EQ(int_err, 0u) << "int bs=" << bs;
      x.plane[0].src.buf = src;
      x.plane[0].src.stride = kStride;
    }
  }

#if CONFIG_VP9_HIGHBITDEPTH
  {
    DECLARE_ALIGNED(32, uint16_t, src16[64 * kStride]);
    std::vector<uint16_t> ref16(kStride * kRefRows);
    DECLARE_ALIGNED(32, uint16_t, second_pred16[64 * 64]);
    for (uint16_t &v : src16) v = static_cast<uint16_t>(NextU32(&rng) & 0x3ff);
    for (uint16_t &v : ref16) v = static_cast<uint16_t>(NextU32(&rng) & 0x3ff);
    for (uint16_t &v : second_pred16)
      v = static_cast<uint16_t>(NextU32(&rng) & 0x3ff);

    cur_buf.flags = YV12_FLAG_HIGHBITDEPTH;
    x.e_mbd.bd = 10;
    x.plane[0].src.buf = CONVERT_TO_BYTEPTR(src16);
    x.e_mbd.plane[0].pre[0].buf =
        CONVERT_TO_BYTEPTR(ref16.data() + kPad * kStride + kPad);
    vp9_setup_scale_factors_for_frame(&sf, 128, 128, 128, 128, 1);

    for (const int bs : kBlockSizes) {
      if (bs == 8) {
        vfp.vf = vpx_highbd_10_variance8x8;
        vfp.svf = vpx_highbd_10_sub_pixel_variance8x8;
        vfp.svaf = vpx_highbd_10_sub_pixel_avg_variance8x8;
      } else {
        vfp.vf = vpx_highbd_10_variance64x64;
        vfp.svf = vpx_highbd_10_sub_pixel_variance64x64;
        vfp.svaf = vpx_highbd_10_sub_pixel_avg_variance64x64;
      }
      for (const MV &start : start_mvs) {
        for (int use_comp = 0; use_comp < 2; ++use_comp) {
          const uint8_t *sec =
              use_comp ? CONVERT_TO_BYTEPTR(second_pred16) : nullptr;
          MV actual_mv = start;
          uint32_t actual_dist = 0;
          uint32_t actual_sse = 0;
          const uint32_t actual_err = vp9_find_best_sub_pixel_tree(
              &x, &actual_mv, &ref_mv, /*allow_hp=*/1, /*error_per_bit=*/64,
              &vfp, /*forced_stop=*/0, /*iters_per_step=*/2,
              /*cost_list=*/nullptr, mvjcost, mvcost, &actual_dist, &actual_sse,
              sec, bs, bs, USE_8_TAPS);

          DECLARE_ALIGNED(32, uint16_t, ref_pred16[64 * 64]);
          DECLARE_ALIGNED(32, uint16_t, avg_pred16[64 * 64]);
          vp9_highbd_build_inter_predictor(
              CONVERT_TO_SHORTPTR(x.e_mbd.plane[0].pre[0].buf), kStride,
              ref_pred16, bs, &actual_mv, &sf, bs, bs, 0,
              vp9_filter_kernels[EIGHTTAP], MV_PRECISION_Q3, 0, 0, 10);
          const uint16_t *eval_ptr = ref_pred16;
          if (sec != nullptr) {
            vpx_highbd_comp_avg_pred(avg_pred16, second_pred16, bs, bs,
                                     ref_pred16, bs);
            eval_ptr = avg_pred16;
          }
          uint32_t expected_sse = 0;
          const uint32_t expected_dist =
              vfp.vf(CONVERT_TO_BYTEPTR(eval_ptr), bs,
                     CONVERT_TO_BYTEPTR(src16), kStride, &expected_sse);
          const MV diff = { static_cast<int16_t>(actual_mv.row - ref_mv.row),
                            static_cast<int16_t>(actual_mv.col - ref_mv.col) };
          const int mv_cost_val =
              mvjcost[((diff.row != 0) ? 2 : 0) | ((diff.col != 0) ? 1 : 0)] +
              mvcost[0][diff.row] + mvcost[1][diff.col];
          const uint32_t expected_mverr =
              static_cast<uint32_t>(ROUND64_POWER_OF_TWO(
                  static_cast<int64_t>(mv_cost_val) * 64,
                  RDDIV_BITS + VP9_PROB_COST_SHIFT - RD_EPB_SHIFT + 4));
          EXPECT_EQ(actual_dist, expected_dist) << "bs=" << bs;
          EXPECT_EQ(actual_sse, expected_sse) << "bs=" << bs;
          EXPECT_EQ(actual_err, expected_dist + expected_mverr) << "bs=" << bs;
        }
      }
      for (int use_comp = 0; use_comp < 2; ++use_comp) {
        const uint8_t *sec =
            use_comp ? CONVERT_TO_BYTEPTR(second_pred16) : nullptr;
        DECLARE_ALIGNED(32, uint16_t, int_pred16[64 * 64]);
        if (sec != nullptr) {
          vpx_highbd_comp_avg_pred(
              int_pred16, second_pred16, bs, bs,
              CONVERT_TO_SHORTPTR(x.e_mbd.plane[0].pre[0].buf), kStride);
        } else {
          const uint16_t *pre16 =
              CONVERT_TO_SHORTPTR(x.e_mbd.plane[0].pre[0].buf);
          for (int r = 0; r < bs; ++r) {
            std::memcpy(int_pred16 + r * bs, pre16 + r * kStride,
                        bs * sizeof(uint16_t));
          }
        }
        MV skip_mv = { 0, 0 };
        uint32_t skip_dist = 0;
        uint32_t skip_sse = 0;
        const uint32_t skip_err = vp9_skip_sub_pixel_tree(
            &x, &skip_mv, &ref_mv, /*allow_hp=*/1, /*error_per_bit=*/64, &vfp,
            /*forced_stop=*/0, /*iters_per_step=*/2, /*cost_list=*/nullptr,
            mvjcost, mvcost, &skip_dist, &skip_sse, sec, bs, bs, USE_8_TAPS);
        uint32_t skip_exp_sse = 0;
        const uint32_t skip_exp_dist =
            vfp.vf(CONVERT_TO_BYTEPTR(int_pred16), bs,
                   CONVERT_TO_BYTEPTR(src16), kStride, &skip_exp_sse);
        const uint32_t skip_exp_mverr =
            static_cast<uint32_t>(ROUND64_POWER_OF_TWO(
                static_cast<int64_t>(mvjcost[3] + mvcost[0][-ref_mv.row] +
                                     mvcost[1][-ref_mv.col]) *
                    64,
                RDDIV_BITS + VP9_PROB_COST_SHIFT - RD_EPB_SHIFT + 4));
        EXPECT_EQ(skip_dist, skip_exp_dist) << "hbd skip bs=" << bs;
        EXPECT_EQ(skip_sse, skip_exp_sse) << "hbd skip bs=" << bs;
        EXPECT_EQ(skip_err, skip_exp_dist + skip_exp_mverr)
            << "hbd skip bs=" << bs;

        x.plane[0].src.buf = CONVERT_TO_BYTEPTR(int_pred16);
        x.plane[0].src.stride = bs;
        MV int_mv = { 0, -1 };
        uint32_t int_dist = 1u;
        uint32_t int_sse = 1u;
        const MV zero_ref = { 0, 0 };
        const uint32_t int_err = vp9_find_best_sub_pixel_tree(
            &x, &int_mv, &zero_ref, /*allow_hp=*/1, /*error_per_bit=*/0, &vfp,
            /*forced_stop=*/2, /*iters_per_step=*/2, /*cost_list=*/nullptr,
            mvjcost, mvcost, &int_dist, &int_sse, sec, bs, bs, USE_8_TAPS);
        EXPECT_EQ(int_mv.row, 0) << "hbd int bs=" << bs;
        EXPECT_EQ(int_mv.col, 0) << "hbd int bs=" << bs;
        EXPECT_EQ(int_dist, 0u) << "hbd int bs=" << bs;
        EXPECT_EQ(int_sse, 0u) << "hbd int bs=" << bs;
        EXPECT_EQ(int_err, 0u) << "hbd int bs=" << bs;
        x.plane[0].src.buf = CONVERT_TO_BYTEPTR(src16);
        x.plane[0].src.stride = kStride;
      }
    }
  }
#endif  // CONFIG_VP9_HIGHBITDEPTH
}

}  // namespace

/*
 *  Copyright (c) 2026 The WebM project authors. All Rights Reserved.
 *
 *  Use of this source code is governed by a BSD-style license
 *  that can be found in the LICENSE file in the root of the source
 *  tree. An additional intellectual property rights grant can be found
 *  in the file PATENTS.  All contributing project authors may
 *  be found in the AUTHORS file in the root of the source tree.
 */

// Tests for encoder search helpers: bit-exactness and speed of
// vp9_model_rd_from_var_lapndz() against the original 64-bit division based
// formulation, and of the 4-way SAD (sdx4df) used by the pattern motion
// searches against 4 single SADs (sdf).

#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <memory>
#include <vector>

#include "gtest/gtest.h"

#include "./vpx_config.h"
#include "./vpx_dsp_rtcd.h"
#include "test/acm_random.h"
#include "vp9/common/vp9_entropymv.h"
#include "vp9/encoder/vp9_encoder.h"
#include "vp9/encoder/vp9_mcomp.h"
#include "vp9/encoder/vp9_rd.h"
#include "vpx/vpx_integer.h"
#include "vpx_ports/bitops.h"
#include "vpx_ports/mem.h"
#include "vpx_ports/vpx_timer.h"

namespace {

using libvpx_test::ACMRandom;

// Copies of the model tables of vp9_rd.c.
const int kRateTabQ10[] = {
  65536, 6086, 5574, 5275, 5063, 4899, 4764, 4651, 4553, 4389, 4255, 4142, 4044,
  3958,  3881, 3811, 3748, 3635, 3538, 3453, 3376, 3307, 3244, 3186, 3133, 3037,
  2952,  2877, 2809, 2747, 2690, 2638, 2589, 2501, 2423, 2353, 2290, 2232, 2179,
  2130,  2084, 2001, 1928, 1862, 1802, 1748, 1698, 1651, 1608, 1530, 1460, 1398,
  1342,  1290, 1243, 1199, 1159, 1086, 1021, 963,  911,  864,  821,  781,  745,
  680,   623,  574,  530,  490,  455,  424,  395,  345,  304,  269,  239,  213,
  190,   171,  154,  126,  104,  87,   73,   61,   52,   44,   38,   28,   21,
  16,    12,   10,   8,    6,    5,    3,    2,    1,    1,    1,    0,    0,
};

const int kDistTabQ10[] = {
  0,    0,    1,    1,    1,    2,    2,    2,    3,    3,    4,    5,    5,
  6,    7,    7,    8,    9,    11,   12,   13,   15,   16,   17,   18,   21,
  24,   26,   29,   31,   34,   36,   39,   44,   49,   54,   59,   64,   69,
  73,   78,   88,   97,   106,  115,  124,  133,  142,  151,  167,  184,  200,
  215,  231,  245,  260,  274,  301,  327,  351,  375,  397,  418,  439,  458,
  495,  528,  559,  587,  613,  637,  659,  680,  717,  749,  777,  801,  823,
  842,  859,  874,  899,  919,  936,  949,  960,  969,  977,  983,  994,  1001,
  1006, 1010, 1013, 1015, 1017, 1018, 1020, 1022, 1022, 1023, 1023, 1023, 1024,
};

const int kXsqIqQ10[] = {
  0,      4,      8,      12,     16,     20,     24,     28,     32,
  40,     48,     56,     64,     72,     80,     88,     96,     112,
  128,    144,    160,    176,    192,    208,    224,    256,    288,
  320,    352,    384,    416,    448,    480,    544,    608,    672,
  736,    800,    864,    928,    992,    1120,   1248,   1376,   1504,
  1632,   1760,   1888,   2016,   2272,   2528,   2784,   3040,   3296,
  3552,   3808,   4064,   4576,   5088,   5600,   6112,   6624,   7136,
  7648,   8160,   9184,   10208,  11232,  12256,  13280,  14304,  15328,
  16352,  18400,  20448,  22496,  24544,  26592,  28640,  30688,  32736,
  36832,  40928,  45024,  49120,  53216,  57312,  61408,  65504,  73696,
  81888,  90080,  98272,  106464, 114656, 122848, 131040, 147424, 163808,
  180192, 196576, 212960, 229344, 245728,
};

const uint32_t kMaxXsqQ10 = 245727;

// vp9_model_rd_from_var_lapndz() as originally written (64-bit division).
void ReferenceModelRd(unsigned int var, unsigned int n_log2, unsigned int qstep,
                      int *rate, int64_t *dist) {
  if (var == 0) {
    *rate = 0;
    *dist = 0;
    return;
  }
  const uint64_t xsq_q10_64 =
      (((uint64_t)qstep * qstep << (n_log2 + 10)) + (var >> 1)) / var;
  const int xsq_q10 = (int)(xsq_q10_64 < kMaxXsqQ10 ? xsq_q10_64 : kMaxXsqQ10);
  const int tmp = (xsq_q10 >> 2) + 8;
  const int k = get_msb(tmp) - 3;
  const int xq = (k << 3) + ((tmp >> k) & 0x7);
  const int a_q10 = ((xsq_q10 - kXsqIqQ10[xq]) << 10) >> (2 + k);
  const int b_q10 = (1 << 10) - a_q10;
  const int r_q10 =
      (kRateTabQ10[xq] * b_q10 + kRateTabQ10[xq + 1] * a_q10) >> 10;
  const int d_q10 =
      (kDistTabQ10[xq] * b_q10 + kDistTabQ10[xq + 1] * a_q10) >> 10;
  *rate = ROUND_POWER_OF_TWO(r_q10 << n_log2, 10 - VP9_PROB_COST_SHIFT);
  *dist = (var * (int64_t)d_q10 + 512) >> 10;
}

struct ModelRdInput {
  unsigned int var;
  unsigned int n_log2;
  unsigned int qstep;
};

// Inputs spanning the callers' ranges: n_log2 in [4, 12] (4x4 to 64x64),
// qstep up to the 12-bit maximum dequant >> 3, and variances from tiny (the
// clamped regime) to the 12-bit maximum.
ModelRdInput RandomModelRdInput(ACMRandom *rnd) {
  ModelRdInput in;
  in.n_log2 = 4 + rnd->Rand8() % 9;
  in.qstep = 1 + rnd->Rand16() % 3700;
  switch (rnd->Rand8() % 4) {
    case 0: in.var = rnd->Rand8(); break;
    case 1: in.var = rnd->Rand16() << (rnd->Rand8() % 8); break;
    case 2: in.var = ((uint32_t)rnd->Rand16() << 15) ^ rnd->Rand16(); break;
    default: in.var = ((uint32_t)rnd->Rand16() << 16) | rnd->Rand16(); break;
  }
  return in;
}

TEST(VP9EncoderSearchTest, ModelRdMatchesReference) {
  ACMRandom rnd(ACMRandom::DeterministicSeed());
  for (int i = 0; i < 2000000; ++i) {
    const ModelRdInput in = RandomModelRdInput(&rnd);
    int rate_ref, rate;
    int64_t dist_ref, dist;
    ReferenceModelRd(in.var, in.n_log2, in.qstep, &rate_ref, &dist_ref);
    vp9_model_rd_from_var_lapndz(in.var, in.n_log2, in.qstep, &rate, &dist);
    ASSERT_EQ(rate_ref, rate) << in.var << " " << in.n_log2 << " " << in.qstep;
    ASSERT_EQ(dist_ref, dist) << in.var << " " << in.n_log2 << " " << in.qstep;
  }
  // Boundaries of the clamp, 32-bit division, var extremes, and qstep == 0.
  for (unsigned int n_log2 = 4; n_log2 <= 12; ++n_log2) {
    for (unsigned int qstep = 0; qstep < 4000; qstep += (qstep == 0 ? 1 : 37)) {
      const uint64_t base = (uint64_t)qstep * qstep << (n_log2 + 10);
      const uint64_t q10_div = (2 * base) / (2 * kMaxXsqQ10 - 1);
      for (int d = -2; d <= 2; ++d) {
        const int64_t v1 = static_cast<int64_t>(q10_div) + d;
        const int64_t v2 =
            base <= ((uint64_t)1 << 32)
                ? static_cast<int64_t>((((uint64_t)1 << 32) - base) * 2) + d
                : -1;
        const int64_t vars[5] = { d == 0 ? 0 : -1, v1, v2, 1,
                                  static_cast<int64_t>(UINT32_MAX) };
        for (int j = 0; j < 5; ++j) {
          if (vars[j] < 0 || vars[j] > static_cast<int64_t>(UINT32_MAX))
            continue;
          const unsigned int var = static_cast<unsigned int>(vars[j]);
          int rate_ref, rate;
          int64_t dist_ref, dist;
          ReferenceModelRd(var, n_log2, qstep, &rate_ref, &dist_ref);
          vp9_model_rd_from_var_lapndz(var, n_log2, qstep, &rate, &dist);
          ASSERT_EQ(rate_ref, rate) << var << " " << n_log2 << " " << qstep;
          ASSERT_EQ(dist_ref, dist) << var << " " << n_log2 << " " << qstep;
        }
      }
    }
  }
}

TEST(VP9EncoderSearchTest, DISABLED_ModelRdSpeed) {
  ACMRandom rnd(ACMRandom::DeterministicSeed());
  const int kNum = 1 << 16;
  const int kRuns = 100;
  std::vector<ModelRdInput> inputs(kNum);
  // Typical inter blocks: the per-pixel variance is mostly small relative to
  // the quantizer step.
  for (int i = 0; i < kNum; ++i) {
    inputs[i].n_log2 = 4 + rnd.Rand8() % 9;
    inputs[i].qstep = 8 + rnd.Rand8() % 120;
    inputs[i].var = (1 + rnd.Rand16() % (inputs[i].qstep * 4))
                    << inputs[i].n_log2;
  }
  int64_t sum = 0;
  int64_t elapsed[2];
  for (int impl = 0; impl < 2; ++impl) {
    vpx_usec_timer timer;
    vpx_usec_timer_start(&timer);
    for (int r = 0; r < kRuns; ++r) {
      for (int i = 0; i < kNum; ++i) {
        int rate;
        int64_t dist;
        if (impl == 0) {
          ReferenceModelRd(inputs[i].var, inputs[i].n_log2, inputs[i].qstep,
                           &rate, &dist);
        } else {
          vp9_model_rd_from_var_lapndz(inputs[i].var, inputs[i].n_log2,
                                       inputs[i].qstep, &rate, &dist);
        }
        sum += rate + dist;
      }
    }
    vpx_usec_timer_mark(&timer);
    elapsed[impl] = vpx_usec_timer_elapsed(&timer);
  }
  printf(
      "model_rd: reference %d us, vp9_model_rd_from_var_lapndz %d us "
      "(%.2fx) [%d]\n",
      static_cast<int>(elapsed[0]), static_cast<int>(elapsed[1]),
      static_cast<double>(elapsed[0]) / elapsed[1], static_cast<int>(sum & 1));
}

typedef unsigned int (*SadFn)(const uint8_t *src, int src_stride,
                              const uint8_t *ref, int ref_stride);
typedef void (*Sad4DFn)(const uint8_t *src, int src_stride,
                        const uint8_t *const ref[4], int ref_stride,
                        uint32_t sad[4]);

struct SadPair {
  int w, h;
};

// The RTCD dispatched functions, as used by the encoder's fn_ptr tables (only
// set up at run time).
void GetSadFns(const SadPair &p, SadFn *sdf, Sad4DFn *sdx4df) {
  switch (p.w * 100 + p.h) {
    case 6464:
      *sdf = vpx_sad64x64;
      *sdx4df = vpx_sad64x64x4d;
      break;
    case 3232:
      *sdf = vpx_sad32x32;
      *sdx4df = vpx_sad32x32x4d;
      break;
    case 1616:
      *sdf = vpx_sad16x16;
      *sdx4df = vpx_sad16x16x4d;
      break;
    case 1608:
      *sdf = vpx_sad16x8;
      *sdx4df = vpx_sad16x8x4d;
      break;
    case 808:
      *sdf = vpx_sad8x8;
      *sdx4df = vpx_sad8x8x4d;
      break;
    default:
      ASSERT_EQ(404, p.w * 100 + p.h);
      *sdf = vpx_sad4x4;
      *sdx4df = vpx_sad4x4x4d;
      break;
  }
}

// The pattern searches compute the SADs of the candidates around the current
// best MV 4 at a time with sdx4df instead of one at a time with sdf; check
// that this gives the same SADs for diamond shaped candidates, and the speed.
class PatternSadTest : public ::testing::TestWithParam<SadPair> {};

const int kRefStride = 64 + 2 * 32;
const int kRefRows = 64 + 2 * 32;

void DiamondCandidates(const uint8_t *center, int scale,
                       const uint8_t *addrs[8]) {
  static const int kDia[8][2] = { { -1, -1 }, { 0, -2 }, { 1, -1 }, { 2, 0 },
                                  { 1, 1 },   { 0, 2 },  { -1, 1 }, { -2, 0 } };
  for (int i = 0; i < 8; ++i) {
    addrs[i] = center + kDia[i][0] * scale * kRefStride + kDia[i][1] * scale;
  }
}

TEST_P(PatternSadTest, MatchesSingleSad) {
  SadFn sdf;
  Sad4DFn sdx4df;
  const int w = GetParam().w, h = GetParam().h;
  ASSERT_NO_FATAL_FAILURE(GetSadFns(GetParam(), &sdf, &sdx4df));
  ACMRandom rnd(ACMRandom::DeterministicSeed());
  DECLARE_ALIGNED(32, uint8_t, src[64 * 64]);
  DECLARE_ALIGNED(32, uint8_t, ref[kRefStride * kRefRows]);
  for (int iter = 0; iter < 200; ++iter) {
    for (int i = 0; i < 64 * 64; ++i) src[i] = rnd.Rand8();
    for (int i = 0; i < kRefStride * kRefRows; ++i) ref[i] = rnd.Rand8();
    const uint8_t *const center = ref + 32 * kRefStride + 32;
    for (int scale = 1; scale <= 16; scale <<= 1) {
      const uint8_t *addrs[8];
      uint32_t sads[8];
      DiamondCandidates(center, scale, addrs);
      sdx4df(src, 64, addrs, kRefStride, sads);
      sdx4df(src, 64, addrs + 4, kRefStride, sads + 4);
      for (int i = 0; i < 8; ++i) {
        ASSERT_EQ(sdf(src, 64, addrs[i], kRefStride), sads[i])
            << w << "x" << h << " scale " << scale << " candidate " << i;
      }
    }
  }
}

TEST_P(PatternSadTest, DISABLED_Speed) {
  SadFn sdf;
  Sad4DFn sdx4df;
  const int w = GetParam().w, h = GetParam().h;
  ASSERT_NO_FATAL_FAILURE(GetSadFns(GetParam(), &sdf, &sdx4df));
  ACMRandom rnd(ACMRandom::DeterministicSeed());
  DECLARE_ALIGNED(32, uint8_t, src[64 * 64]);
  DECLARE_ALIGNED(32, uint8_t, ref[kRefStride * kRefRows]);
  for (int i = 0; i < 64 * 64; ++i) src[i] = rnd.Rand8();
  for (int i = 0; i < kRefStride * kRefRows; ++i) ref[i] = rnd.Rand8();
  const uint8_t *addrs[8];
  DiamondCandidates(ref + 32 * kRefStride + 32, 4, addrs);
  const int kRuns = (1 << 27) / (w * h);
  uint32_t sads[8];
  uint64_t acc = 0;
  int64_t elapsed[2];
  for (int impl = 0; impl < 2; ++impl) {
    vpx_usec_timer timer;
    vpx_usec_timer_start(&timer);
    for (int r = 0; r < kRuns; ++r) {
      if (impl == 0) {
        for (int i = 0; i < 8; ++i)
          sads[i] = sdf(src, 64, addrs[i], kRefStride);
      } else {
        sdx4df(src, 64, addrs, kRefStride, sads);
        sdx4df(src, 64, addrs + 4, kRefStride, sads + 4);
      }
      acc += sads[r & 7];
    }
    vpx_usec_timer_mark(&timer);
    elapsed[impl] = vpx_usec_timer_elapsed(&timer);
  }
  printf(
      "%2dx%-2d 8 candidates: 8 x sdf %6d us, 2 x sdx4df %6d us (%.2fx) "
      "[%u]\n",
      w, h, static_cast<int>(elapsed[0]), static_cast<int>(elapsed[1]),
      static_cast<double>(elapsed[0]) / elapsed[1],
      static_cast<unsigned>(acc & 1));
}

int g_sdx4df_calls = 0;
const uint8_t *g_ref_origin = nullptr;
int g_ref_stride = 0;
int g_ref_rows = 0;
MvLimits g_active_limits = { 0, 0, 0, 0 };

bool CheckRefInLimits(const uint8_t *ref) {
  const ptrdiff_t diff = ref - g_ref_origin;
  if (diff < 0 || diff >= static_cast<ptrdiff_t>(g_ref_stride) * g_ref_rows) {
    ADD_FAILURE() << "ref out of bounds: diff=" << diff;
    return false;
  }
  const int row = static_cast<int>(diff / g_ref_stride) - 64;
  const int col = static_cast<int>(diff % g_ref_stride) - 64;
  if (row < g_active_limits.row_min || row > g_active_limits.row_max ||
      col < g_active_limits.col_min || col > g_active_limits.col_max) {
    ADD_FAILURE() << "ref (" << row << ", " << col << ") outside mv_limits";
    return false;
  }
  return true;
}

unsigned int CheckedSad16x16(const uint8_t *src, int src_stride,
                             const uint8_t *ref, int ref_stride) {
  if (!CheckRefInLimits(ref)) return 0;
  return vpx_sad16x16(src, src_stride, ref, ref_stride);
}

void ReferenceSad16x16x4d(const uint8_t *src, int src_stride,
                          const uint8_t *const ref_array[4], int ref_stride,
                          unsigned int sad_array[4]) {
  for (int i = 0; i < 4; ++i) {
    sad_array[i] = CheckedSad16x16(src, src_stride, ref_array[i], ref_stride);
  }
}

void CountingSad16x16x4d(const uint8_t *src, int src_stride,
                         const uint8_t *const ref_array[4], int ref_stride,
                         unsigned int sad_array[4]) {
  for (int i = 0; i < 4; ++i) {
    if (!CheckRefInLimits(ref_array[i])) {
      memset(sad_array, 0, sizeof(unsigned int) * 4);
      return;
    }
  }
  ++g_sdx4df_calls;
  vpx_sad16x16x4d(src, src_stride, ref_array, ref_stride, sad_array);
}

// Verifies vp9_full_pixel_search() with all pattern search methods (HEX,
// FAST_HEX, SQUARE, BIGDIA, FAST_DIAMOND) produces identical MVs, variances,
// and neighbor cost_list values whether 4-way SADs are computed batched with
// sdx4df or individually via sdf.
TEST(VP9EncoderSearchTest, PatternSearchMatchesSingleSad) {
  static const SEARCH_METHODS kMethods[] = {
    HEX, FAST_HEX, SQUARE, BIGDIA, FAST_DIAMOND,
  };
  const int kStride = 16 + 2 * 64;
  const int kRows = 16 + 2 * 64;
  std::unique_ptr<VP9_COMP> cpi_batched(new VP9_COMP());
  std::unique_ptr<VP9_COMP> cpi_single(new VP9_COMP());
  std::unique_ptr<MACROBLOCK> x(new MACROBLOCK());
  std::vector<int> cost_r(2 * MV_MAX);
  std::vector<int> cost_c(2 * MV_MAX);
  int joint_costs[4] = { 600, 300, 300, 300 };
  DECLARE_ALIGNED(32, uint8_t, src[16 * 16]);
  std::vector<uint8_t> ref(kStride * kRows);
  for (int i = 0; i < 2 * MV_MAX; ++i) {
    const int d = i - MV_MAX;
    cost_r[i] = d == 0 ? 0 : 128 + abs(d) * 32;
    cost_c[i] = d == 0 ? 0 : 128 + abs(d) * 32;
  }
  x->plane[0].src.buf = src;
  x->plane[0].src.stride = 16;
  x->e_mbd.plane[0].pre[0].buf = ref.data() + 64 * kStride + 64;
  x->e_mbd.plane[0].pre[0].stride = kStride;
  for (int i = 0; i < 4; ++i) {
    x->nmvjointcost[i] = joint_costs[i];
    x->nmvjointsadcost[i] = joint_costs[i];
  }
  x->nmvcost[0] = &cost_r[MV_MAX];
  x->nmvcost[1] = &cost_c[MV_MAX];
  x->mvcost = x->nmvcost;
  x->nmvsadcost[0] = &cost_r[MV_MAX];
  x->nmvsadcost[1] = &cost_c[MV_MAX];

  vp9_variance_fn_ptr_t &vfp_batched = cpi_batched->fn_ptr[BLOCK_16X16];
  vfp_batched.sdf = CheckedSad16x16;
  vfp_batched.sdx4df = CountingSad16x16x4d;
  vfp_batched.vf = vpx_variance16x16;
  vfp_batched.svf = vpx_sub_pixel_variance16x16;
  vp9_variance_fn_ptr_t &vfp_single = cpi_single->fn_ptr[BLOCK_16X16];
  vfp_single.sdf = CheckedSad16x16;
  vfp_single.sdx4df = ReferenceSad16x16x4d;
  vfp_single.vf = vpx_variance16x16;
  vfp_single.svf = vpx_sub_pixel_variance16x16;
  struct RefOriginGuard {
    explicit RefOriginGuard(const uint8_t *origin, int stride, int rows) {
      g_ref_origin = origin;
      g_ref_stride = stride;
      g_ref_rows = rows;
    }
    ~RefOriginGuard() { g_ref_origin = nullptr; }
  } ref_origin_guard(ref.data(), kStride, kRows);

  ACMRandom rnd(ACMRandom::DeterministicSeed());
  for (int iter = 0; iter < 50; ++iter) {
    for (int i = 0; i < 16 * 16; ++i) src[i] = rnd.Rand8();
    for (int i = 0; i < kStride * kRows; ++i) ref[i] = rnd.Rand8();
    const bool tight_limits = (iter % 3 == 0);
    const int lim = tight_limits ? 5 : 48;
    x->mv_limits.row_min = -lim;
    x->mv_limits.row_max = lim;
    x->mv_limits.col_min = -lim;
    x->mv_limits.col_max = lim;
    g_active_limits = x->mv_limits;

    const MV ref_mv = { static_cast<int16_t>(((iter % 5) - 2) * 8),
                        static_cast<int16_t>((((iter / 5) % 5) - 2) * 8) };
    for (size_t m = 0; m < sizeof(kMethods) / sizeof(kMethods[0]); ++m) {
      const int step_param = (iter + static_cast<int>(m)) % 9;
      const int sadpb = 64 + (iter & 1) * 128;
      const int mvp_range = (iter % 6 == 0) ? 12 : 4;
      MV mvp_b = {
        static_cast<int16_t>((rnd.Rand8() % (2 * mvp_range + 1)) - mvp_range),
        static_cast<int16_t>((rnd.Rand8() % (2 * mvp_range + 1)) - mvp_range)
      };
      MV mvp_s = mvp_b;
      MV best_b = { 0, 0 }, best_s = { 0, 0 };
      int cost_list_b[5], cost_list_s[5];
      const bool use_cost_list = (iter & 1) != 0;
      g_sdx4df_calls = 0;
      const int var_b = vp9_full_pixel_search(
          cpi_batched.get(), x.get(), BLOCK_16X16, &mvp_b, step_param,
          kMethods[m], sadpb, use_cost_list ? cost_list_b : nullptr, &ref_mv,
          &best_b, INT_MAX, 0);
      if (!tight_limits && step_param < MAX_MVSEARCH_STEPS - 2) {
        EXPECT_GT(g_sdx4df_calls, 0) << "method " << kMethods[m];
      }
      const int var_s = vp9_full_pixel_search(
          cpi_single.get(), x.get(), BLOCK_16X16, &mvp_s, step_param,
          kMethods[m], sadpb, use_cost_list ? cost_list_s : nullptr, &ref_mv,
          &best_s, INT_MAX, 0);
      ASSERT_EQ(var_s, var_b) << "iter " << iter << " method " << kMethods[m];
      ASSERT_EQ(best_s.row, best_b.row)
          << "iter " << iter << " method " << kMethods[m];
      ASSERT_EQ(best_s.col, best_b.col)
          << "iter " << iter << " method " << kMethods[m];
      if (use_cost_list) {
        for (int c = 0; c < 5; ++c) {
          ASSERT_EQ(cost_list_s[c], cost_list_b[c])
              << "iter " << iter << " method " << kMethods[m] << " idx " << c;
        }
      }
    }
  }
}

INSTANTIATE_TEST_SUITE_P(RTCD, PatternSadTest,
                         ::testing::Values(SadPair{ 64, 64 }, SadPair{ 32, 32 },
                                           SadPair{ 16, 16 }, SadPair{ 16, 8 },
                                           SadPair{ 8, 8 }, SadPair{ 4, 4 }));

}  // namespace

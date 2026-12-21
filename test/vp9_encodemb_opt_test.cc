/*
 *  Copyright (c) 2026 The WebM project authors. All Rights Reserved.
 *
 *  Use of this source code is governed by a BSD-style license
 *  that can be found in the LICENSE file in the root of the source
 *  tree. An additional intellectual property rights grant can be found
 *  in the file PATENTS.  All contributing project authors may
 *  be found in the AUTHORS file in the root of the source tree.
 */

// Tests for the trellis coefficient optimization (vp9_optimize_b()) and the
// zero run rate helpers of vp9_encodemb.h: bit-exactness against the
// straightforward per-coefficient reference implementation, the scan order
// properties the optimized code relies on, and a speed comparison.

#include <stdlib.h>
#include <string.h>

#include <memory>

#include "gtest/gtest.h"

#include "./vpx_config.h"
#include "test/acm_random.h"
#include "vp9/common/vp9_blockd.h"
#include "vp9/common/vp9_entropy.h"
#include "vp9/common/vp9_onyxc_int.h"
#include "vp9/common/vp9_scan.h"
#include "vp9/encoder/vp9_block.h"
#include "vp9/encoder/vp9_encodemb.h"
#include "vp9/encoder/vp9_rd.h"
#include "vp9/encoder/vp9_tokenize.h"
#include "vpx_mem/vpx_mem.h"
#include "vpx_ports/mem.h"
#include "vpx_ports/vpx_timer.h"

namespace {

using libvpx_test::ACMRandom;

const int kNumTxTypes = TX_TYPES;
const PREDICTION_MODE kTxTypeToMode[kNumTxTypes] = { DC_PRED, V_PRED, H_PRED,
                                                     TM_PRED };

// Straightforward per-coefficient trellis RDO, i.e. vp9_optimize_b_nonzero()
// before it was optimized to skip zero coefficients. Kept here as the
// bit-exactness reference.
const int kPlaneRdMult[REF_TYPES][PLANE_TYPES] = {
  { 10, 6 },
  { 8, 5 },
};

int RightShiftPossiblyNegative(int num, int shift) {
  if (shift <= 0) return num;
  if (shift >= 31) return num >= 0 ? 0 : -1;
  return (num >= 0) ? num >> shift : -((-num) >> shift);
}

int ReferenceOptimizeB(MACROBLOCK *mb, int plane, int block, TX_SIZE tx_size,
                       int ctx, int *rate) {
  MACROBLOCKD *const xd = &mb->e_mbd;
  struct macroblock_plane *const p = &mb->plane[plane];
  struct macroblockd_plane *const pd = &xd->plane[plane];
  const int ref = is_inter_block(xd->mi[0]);
  // Every entry read is written first; the initialization only silences
  // -Wmaybe-uninitialized.
  uint8_t token_cache[MAX_SCAN_VALUE + 1] = { 0 };
  const tran_low_t *const coeff = BLOCK_OFFSET(p->coeff, block);
  tran_low_t *const qcoeff = BLOCK_OFFSET(p->qcoeff, block);
  tran_low_t *const dqcoeff = BLOCK_OFFSET(pd->dqcoeff, block);
  const int eob = p->eobs[block];
  const PLANE_TYPE plane_type = get_plane_type(plane);
  const int default_eob = 16 << (tx_size << 1);
  const int shift = (tx_size == TX_32X32);
  const int16_t *const dequant_ptr = pd->dequant;
  const uint8_t *const band_translate = get_band_translate(tx_size);
  const ScanOrder *const so = get_scan(xd, tx_size, plane_type, block);
  const int16_t *const scan = so->scan;
  const int16_t *const nb = so->neighbors;
  const int sharpness = mb->sharpness;
  const int64_t rdadj = (int64_t)mb->rdmult * kPlaneRdMult[ref][plane_type];
  const int64_t rdmult =
      (sharpness == 0 ? rdadj >> 1
                      : (rdadj * (8 - sharpness + xd->mi[0]->segment_id)) >> 4);
  const int64_t rddiv = mb->rddiv;
  int i, final_eob = 0;
  int count_high_values_after_eob = 0;
#if CONFIG_VP9_HIGHBITDEPTH
  const int hbd = (xd->cur_buf->flags & YV12_FLAG_HIGHBITDEPTH) != 0;
  const int bd_shift = hbd ? xd->bd - 8 : 0;
  const uint16_t *cat6_high_cost = vp9_get_high_cost_table(xd->bd);
#else
  const int bd_shift = 0;
  const uint16_t *cat6_high_cost = vp9_get_high_cost_table(8);
#endif
  uint16_t (*const token_costs)[2][COEFF_CONTEXTS][VP9_TOKEN_COST_STRIDE] =
      mb->token_costs[tx_size][plane_type][ref];
  int64_t accu_rate = 0;
  int64_t accu_error = ((int64_t)1) << 50;
  int64_t rate0 = vp9_empty_block_rate(mb, plane, tx_size, ctx);
  int64_t best_block_rd_cost = RDCOST(rdmult, rddiv, rate0, accu_error);
  int64_t best_rate = rate0;
  int x_prev = 1;
  tran_low_t before_best_eob_qc = 0;
  tran_low_t before_best_eob_dqc = 0;

  for (i = 0; i < eob; i++) {
    const int rc = scan[i];
    const int x = qcoeff[rc];
    const int ctx_cur = (i == 0) ? ctx : get_coef_context(nb, token_cache, i);
    const int sel = (x_prev == 0);
    uint16_t (*const tc_cur)[2][COEFF_CONTEXTS][VP9_TOKEN_COST_STRIDE] =
        token_costs + band_translate[i];
    if (x == 0) {
      token_cache[rc] = 0;
      accu_rate += (*tc_cur)[sel][ctx_cur][vp9_get_token(x)];
      x_prev = 0;
      continue;
    }
    const int dqv = dequant_ptr[rc != 0];
    const int dz =
        RightShiftPossiblyNegative((0 - coeff[rc]) * (1 << shift), bd_shift);
    const int64_t dist_zero = (int64_t)dz * dz;
    const int diff0 = RightShiftPossiblyNegative(
        (dqcoeff[rc] - coeff[rc]) * (1 << shift), bd_shift);
    const int64_t dist0 = (int64_t)diff0 * diff0;
    const int sign = -(x < 0);
    const int x1 = x - 2 * sign - 1;
    int64_t dist1;
    if (x1 != 0) {
      const int diff1 = diff0 - (((dqv >> bd_shift) + sign) ^ sign);
      dist1 = (int64_t)diff1 * diff1;
    } else {
      dist1 = dist_zero;
    }
    int16_t t0, t1;
    const int64_t r0 = vp9_get_token_cost(x, &t0, cat6_high_cost) +
                       (*tc_cur)[sel][ctx_cur][t0];
    const int64_t r1 = vp9_get_token_cost(x1, &t1, cat6_high_cost) +
                       (*tc_cur)[sel][ctx_cur][t1];
    const int e_t0 = vp9_pt_energy_class[t0];
    const int e_t1 = vp9_pt_energy_class[t1];
    int64_t nb0 = 0, nb1 = 0, neb0 = 0, neb1 = 0;
    if (i < default_eob - 1) {
      uint16_t (*const tc_next)[2][COEFF_CONTEXTS][VP9_TOKEN_COST_STRIDE] =
          token_costs + band_translate[i + 1];
      const int token_next =
          (i + 1 != eob) ? vp9_get_token(qcoeff[scan[i + 1]]) : EOB_TOKEN;
      const int n0 = nb[2 * (i + 1)];
      const int n1 = nb[2 * (i + 1) + 1];
      const int e0 = (n0 == rc) ? 0 : token_cache[n0];
      const int e1 = (n1 == rc) ? 0 : token_cache[n1];
      const int ctx0 =
          (1 + ((n0 == rc) ? e_t0 : e0) + ((n1 == rc) ? e_t0 : e1)) >> 1;
      const int ctx1 =
          (1 + ((n0 == rc) ? e_t1 : e0) + ((n1 == rc) ? e_t1 : e1)) >> 1;
      nb0 = (*tc_next)[0][ctx0][token_next];
      neb0 = (*tc_next)[0][ctx0][EOB_TOKEN];
      nb1 = (*tc_next)[x1 == 0][ctx1][token_next];
      if (x1 != 0) neb1 = (*tc_next)[0][ctx1][EOB_TOKEN];
    }
    const int64_t rd0 = RDCOST(rdmult, rddiv, r0 + nb0, dist0);
    const int64_t rd1 = RDCOST(rdmult, rddiv, r1 + nb1, dist1);
    const int better = rd1 < rd0;
    const int64_t eob_rate0 = accu_rate + r0 + neb0;
    const int64_t eob_cost0 =
        RDCOST(rdmult, rddiv, eob_rate0, accu_error + dist0 - dist_zero);
    int64_t eob_rate1 = eob_rate0, eob_cost1 = eob_cost0;
    int eob_better = 0;
    if (x1 != 0) {
      eob_rate1 = accu_rate + r1 + neb1;
      eob_cost1 =
          RDCOST(rdmult, rddiv, eob_rate1, accu_error + dist1 - dist_zero);
      eob_better = eob_cost1 < eob_cost0;
    }
    const int dqc0 = dqcoeff[rc];
    int dqc1 = 0;
    if ((better || eob_better) && x1 != 0) {
      dqc1 = RightShiftPossiblyNegative(x1 * dqv, shift);
    }
    if (better) {
      qcoeff[rc] = x1;
      dqcoeff[rc] = dqc1;
      accu_rate += r1;
      accu_error += dist1 - dist_zero;
      token_cache[rc] = e_t1;
    } else {
      accu_rate += r0;
      accu_error += dist0 - dist_zero;
      token_cache[rc] = e_t0;
    }
    if (sharpness > 0 && abs(qcoeff[rc]) > 1) count_high_values_after_eob++;
    x_prev = qcoeff[rc];
    const int use_x1 = (x1 != 0) && eob_better;
    const int64_t best_cur = use_x1 ? eob_cost1 : eob_cost0;
    if (best_cur < best_block_rd_cost) {
      best_block_rd_cost = best_cur;
      final_eob = i + 1;
      count_high_values_after_eob = 0;
      best_rate = use_x1 ? eob_rate1 : eob_rate0;
      before_best_eob_qc = use_x1 ? x1 : x;
      before_best_eob_dqc = use_x1 ? dqc1 : dqc0;
    }
  }
  if (count_high_values_after_eob > 0) {
    for (final_eob = eob - 1; final_eob >= 0; final_eob--) {
      if (qcoeff[scan[final_eob]]) break;
    }
    final_eob++;
  } else {
    if (final_eob > 0) {
      qcoeff[scan[final_eob - 1]] = before_best_eob_qc;
      dqcoeff[scan[final_eob - 1]] = before_best_eob_dqc;
    }
    for (i = final_eob; i < eob; i++) {
      qcoeff[scan[i]] = 0;
      dqcoeff[scan[i]] = 0;
    }
  }
  if (rate) *rate = (count_high_values_after_eob > 0) ? -1 : (int)best_rate;
  p->eobs[block] = final_eob;
  return final_eob;
}

// A randomly generated, consistently quantized transform block.
struct TestBlock {
  TX_SIZE tx_size;
  int plane;
  int ctx;
  int is_inter;
  int tx_type;
  int sharpness;
  int segment_id;
  int rdmult;
  int bit_depth;
  int16_t dequant[2];
  int eob;
  DECLARE_ALIGNED(32, tran_low_t, coeff[1024]);
  DECLARE_ALIGNED(32, tran_low_t, qcoeff[1024]);
  DECLARE_ALIGNED(32, tran_low_t, dqcoeff[1024]);
};

class EncodeMbOptTest : public ::testing::Test {
 protected:
  void SetUp() override {
    mb_ = static_cast<MACROBLOCK *>(
        vpx_memalign(alignof(MACROBLOCK), sizeof(*mb_)));
    ASSERT_NE(mb_, nullptr);
    memset(mb_, 0, sizeof(*mb_));
    memset(&mi_, 0, sizeof(mi_));
    memset(&buf_, 0, sizeof(buf_));
    mi_ptr_ = &mi_;
    mb_->e_mbd.mi = &mi_ptr_;
    mb_->e_mbd.cur_buf = &buf_;
    mb_->rddiv = RDDIV_BITS;
  }

  void TearDown() override { vpx_free(mb_); }

  // Random token costs in the typical range of vp9_fill_token_costs().
  void RandomizeTokenCosts(ACMRandom *rnd) {
    uint16_t *const costs = &mb_->token_costs[0][0][0][0][0][0][0];
    const size_t n = sizeof(mb_->token_costs) / sizeof(*costs);
    for (size_t i = 0; i < n; ++i) costs[i] = 20 + rnd->Rand16() % 6000;
  }

  // Generates a block with a nonzero density of about 'density' / 256 up to
  // the EOB, consistent with the quantizer: |dqcoeff - coeff| <= dqv / 2 and
  // dqcoeff == 0 wherever qcoeff == 0. If 'decay' is set, the density
  // decreases with the cube of the scan position, from 4 * density / 256 at
  // the DC to 0 at the EOB, as with real (low frequency heavy) residuals; it
  // is uniform otherwise.
  void RandomBlock(ACMRandom *rnd, TX_SIZE tx_size, int density, int decay,
                   int bit_depth, TestBlock *b) {
    const int n = 16 << (tx_size << 1);
    const int bd_scale = 1 << (bit_depth - 8);
    const int shift = (tx_size == TX_32X32);
    b->tx_size = tx_size;
    b->plane = rnd->Rand8() % 3;
    b->ctx = rnd->Rand8() % 3;
    b->is_inter = rnd->Rand8() & 1;
    b->tx_type = rnd->Rand8() % kNumTxTypes;
    b->sharpness = (rnd->Rand8() % 4 == 0) ? 1 + rnd->Rand8() % 7 : 0;
    b->segment_id = rnd->Rand8() % MAX_SEGMENTS;
    b->rdmult = 30 + rnd->Rand16() % 4000;
    b->bit_depth = bit_depth;
    b->dequant[0] = (8 + rnd->Rand16() % 600) * bd_scale;
    b->dequant[1] = (8 + rnd->Rand16() % 600) * bd_scale;
    b->eob = 1 + rnd->Rand16() % n;
    memset(b->coeff, 0, sizeof(b->coeff));
    memset(b->qcoeff, 0, sizeof(b->qcoeff));
    memset(b->dqcoeff, 0, sizeof(b->dqcoeff));

    mi_.ref_frame[0] = b->is_inter ? LAST_FRAME : INTRA_FRAME;
    mi_.sb_type = BLOCK_64X64;
    mi_.mode = kTxTypeToMode[b->tx_type];
    const ScanOrder *const so =
        get_scan(&mb_->e_mbd, tx_size, get_plane_type(b->plane), 0);
    for (int i = 0; i < b->eob; ++i) {
      const int rc = so->scan[i];
      const int dqv = b->dequant[rc != 0];
      const int sign = (rnd->Rand8() & 1) ? -1 : 1;
      const int64_t left = b->eob - i;
      const int threshold = decay ? (int)(4 * density * left * left * left /
                                          ((int64_t)b->eob * b->eob * b->eob))
                                  : density;
      const int nonzero = (i == b->eob - 1) || (rnd->Rand8() < threshold);
      // Rounding offset within (-dqv / 2, dqv / 2).
      const int r = (int)(rnd->Rand16() % dqv) - dqv / 2;
      if (nonzero) {
        int q;
        const int u = rnd->Rand8();
        if (u < 160) {
          q = 1;
        } else if (u < 230) {
          q = 2 + rnd->Rand8() % 4;
        } else if (u < 254) {
          q = 6 + rnd->Rand8() % 60;
        } else {
          q = 67 + rnd->Rand16() % 2000;  // CATEGORY6_TOKEN
        }
        {
          // Keep quantized and unquantized coefficients within tran_low_t.
          const int max_coeff = 32767 * bd_scale;
          const int max_q =
              (int)((((int64_t)max_coeff << shift) - dqv / 4) / dqv);
          if (q > max_q) q = max_q > 1 ? max_q : 1;
        }
        b->qcoeff[rc] = sign * q;
        b->dqcoeff[rc] = sign * ((q * dqv) >> shift);
        b->coeff[rc] = sign * ((q * dqv + r / 2) >> shift);
      } else {
        // Quantized to zero.
        b->coeff[rc] = RightShiftPossiblyNegative(r / 2, shift);
      }
    }
  }

  // Loads 'b' into mb_ (plane block 0) and runs either vp9_optimize_b() or
  // the reference. Returns the eob; outputs are left in qcoeff/dqcoeff.
  int Run(const TestBlock &b, int reference, int use_rate, int *rate,
          tran_low_t *qcoeff, tran_low_t *dqcoeff, tran_low_t *coeff) {
    const int n = 16 << (b.tx_size << 1);
    MACROBLOCKD *const xd = &mb_->e_mbd;
    mi_.ref_frame[0] = b.is_inter ? LAST_FRAME : INTRA_FRAME;
    mi_.sb_type = BLOCK_64X64;
    mi_.mode = kTxTypeToMode[b.tx_type];
    mi_.segment_id = b.segment_id;
    mb_->sharpness = b.sharpness;
    mb_->rdmult = b.rdmult;
#if CONFIG_VP9_HIGHBITDEPTH
    buf_.flags = b.bit_depth > 8 ? YV12_FLAG_HIGHBITDEPTH : 0;
    xd->bd = b.bit_depth;
#endif
    memcpy(coeff, b.coeff, n * sizeof(*coeff));
    memcpy(qcoeff, b.qcoeff, n * sizeof(*qcoeff));
    memcpy(dqcoeff, b.dqcoeff, n * sizeof(*dqcoeff));
    mb_->plane[b.plane].coeff = coeff;
    mb_->plane[b.plane].qcoeff = qcoeff;
    mb_->plane[b.plane].eobs = eobs_;
    xd->plane[b.plane].dqcoeff = dqcoeff;
    xd->plane[b.plane].dequant = b.dequant;
    eobs_[0] = b.eob;
    *rate = 0;
    const int eob = reference
                        ? ReferenceOptimizeB(mb_, b.plane, 0, b.tx_size, b.ctx,
                                             use_rate ? rate : nullptr)
                        : vp9_optimize_b(mb_, b.plane, 0, b.tx_size, b.ctx,
                                         use_rate ? rate : nullptr);
    EXPECT_EQ(eob, eobs_[0]);
    return eob;
  }

  void CheckMatches(int bit_depth, int iterations) {
    ACMRandom rnd(ACMRandom::DeterministicSeed());
    std::unique_ptr<TestBlock> b(new TestBlock);
    DECLARE_ALIGNED(32, tran_low_t, c[1024]);
    DECLARE_ALIGNED(32, tran_low_t, q_ref[1024]);
    DECLARE_ALIGNED(32, tran_low_t, dq_ref[1024]);
    DECLARE_ALIGNED(32, tran_low_t, q_opt[1024]);
    DECLARE_ALIGNED(32, tran_low_t, dq_opt[1024]);
    static const int kDensities[] = { 4, 20, 60, 140, 255 };
    for (int iter = 0; iter < iterations; ++iter) {
      if (iter % 64 == 0) RandomizeTokenCosts(&rnd);
      const TX_SIZE tx_size = static_cast<TX_SIZE>(iter % TX_SIZES);
      const int density = kDensities[(iter / TX_SIZES) % 5];
      RandomBlock(&rnd, tx_size, density, iter & 1, bit_depth, b.get());
      const int n = 16 << (tx_size << 1);
      const int use_rate = rnd.Rand8() & 1;
      int rate_ref, rate_opt;
      const int eob_ref = Run(*b, 1, use_rate, &rate_ref, q_ref, dq_ref, c);
      const int eob_opt = Run(*b, 0, use_rate, &rate_opt, q_opt, dq_opt, c);
      ASSERT_EQ(eob_ref, eob_opt) << "iter " << iter << " tx " << tx_size;
      ASSERT_EQ(rate_ref, rate_opt) << "iter " << iter << " tx " << tx_size;
      ASSERT_EQ(0, memcmp(q_ref, q_opt, n * sizeof(*q_ref)))
          << "iter " << iter << " tx " << tx_size;
      ASSERT_EQ(0, memcmp(dq_ref, dq_opt, n * sizeof(*dq_ref)))
          << "iter " << iter << " tx " << tx_size;
    }
  }

  MACROBLOCK *mb_;
  MODE_INFO mi_;
  MODE_INFO *mi_ptr_;
  YV12_BUFFER_CONFIG buf_;
  uint16_t eobs_[1];
};

// The bulk zero run accounting relies on the neighbors of every coefficient
// being its above and/or left coefficients, and on iscan[] being the 1-based
// inverse of scan[].
TEST(VP9EncodeMbOptScanTest, ScanNeighborsAreAboveOrLeft) {
  for (int tx_size = TX_4X4; tx_size < TX_SIZES; ++tx_size) {
    const int bw = 4 << tx_size;
    for (int tx_type = -1; tx_type < kNumTxTypes; ++tx_type) {
      const ScanOrder *const so = tx_type < 0
                                      ? &vp9_default_scan_orders[tx_size]
                                      : &vp9_scan_orders[tx_size][tx_type];
      for (int i = 0; i < bw * bw; ++i) {
        const int rc = so->scan[i];
        ASSERT_EQ(i + 1, so->iscan[rc]);
        if (i == 0) continue;
        for (int k = 0; k < MAX_NEIGHBORS; ++k) {
          const int n = so->neighbors[MAX_NEIGHBORS * i + k];
          const bool above = rc >= bw && n == rc - bw;
          const bool left = (rc % bw) != 0 && n == rc - 1;
          ASSERT_TRUE(above || left) << "tx_size " << tx_size << " tx_type "
                                     << tx_type << " pos " << i;
        }
      }
    }
  }
}

// Bulk zero run accounting must match the per-coefficient sum whenever every
// zero coefficient with a nonzero energy class neighbor is flagged.
TEST(VP9EncodeMbOptScanTest, ZeroRunRateMatchesExact) {
  ACMRandom rnd(ACMRandom::DeterministicSeed());
  static uint16_t token_costs[COEF_BANDS][2][COEFF_CONTEXTS]
                             [VP9_TOKEN_COST_STRIDE];
  for (int iter = 0; iter < 2000; ++iter) {
    const TX_SIZE tx_size = static_cast<TX_SIZE>(TX_16X16 + (iter & 1));
    const int n = 16 << (tx_size << 1);
    const ScanOrder *const so =
        &vp9_scan_orders[tx_size][rnd.Rand8() % kNumTxTypes];
    uint8_t token_cache[MAX_SCAN_VALUE + 1];
    uint32_t dirty_mask[VP9_SCAN_MASK_WORDS];
    uint8_t is_zero[MAX_SCAN_VALUE + 1];
    uint16_t *const costs = &token_costs[0][0][0][0];
    for (size_t i = 0; i < sizeof(token_costs) / sizeof(*costs); ++i) {
      costs[i] = rnd.Rand16() % 5000;
    }
    vp9_clear_token_cache(token_cache, tx_size);
    memset(dirty_mask, 0, sizeof(dirty_mask));
    const int density = 1 + rnd.Rand8() % 64;
    for (int i = 0; i < n; ++i) {
      const int rc = so->scan[i];
      is_zero[i] = rnd.Rand8() >= density;
      if (!is_zero[i]) {
        // Energy class 0 is possible for coefficients reduced to zero.
        token_cache[rc] = rnd.Rand8() % (MAX_ENERGY_CLASS + 1);
        if (token_cache[rc]) {
          vp9_flag_neighbor_users(dirty_mask, so->iscan, rc, tx_size + 2);
        }
      }
    }
    // Check every maximal zero run.
    for (int i = 1; i < n;) {
      if (!is_zero[i]) {
        ++i;
        continue;
      }
      int end = i;
      while (end < n && is_zero[end]) ++end;
      const int64_t exact =
          vp9_zero_run_rate(token_costs, get_band_translate(tx_size),
                            so->neighbors, token_cache, nullptr, i, end);
      const int64_t bulk =
          vp9_zero_run_rate(token_costs, get_band_translate(tx_size),
                            so->neighbors, token_cache, dirty_mask, i, end);
      ASSERT_EQ(exact, bulk) << "iter " << iter << " run " << i << "-" << end;
      i = end;
    }
  }
}

TEST_F(EncodeMbOptTest, OptimizeBMatchesReference8Bit) {
  CheckMatches(8, 20000);
}

#if CONFIG_VP9_HIGHBITDEPTH
TEST_F(EncodeMbOptTest, OptimizeBMatchesReference10Bit) {
  CheckMatches(10, 20000);
}

TEST_F(EncodeMbOptTest, OptimizeBMatchesReference12Bit) {
  CheckMatches(12, 10000);
}
#endif  // CONFIG_VP9_HIGHBITDEPTH

// Speed of vp9_optimize_b() vs. the reference on sparse blocks typical of
// --good --cpu-used=0/1 encodes (~10% nonzero coefficients up to the EOB,
// mostly at low frequencies). Note the timings include restoring the input
// coefficients before every call.
TEST_F(EncodeMbOptTest, DISABLED_Speed) {
  ACMRandom rnd(ACMRandom::DeterministicSeed());
  const int kNumBlocks = 256;
  const int kRuns = 200;
  std::unique_ptr<TestBlock[]> blocks(new TestBlock[kNumBlocks]);
  DECLARE_ALIGNED(32, tran_low_t, c[1024]);
  DECLARE_ALIGNED(32, tran_low_t, q[1024]);
  DECLARE_ALIGNED(32, tran_low_t, dq[1024]);
  RandomizeTokenCosts(&rnd);
  for (int tx = TX_4X4; tx < TX_SIZES; ++tx) {
    for (int i = 0; i < kNumBlocks; ++i) {
      RandomBlock(&rnd, static_cast<TX_SIZE>(tx), 26, 1, 8, &blocks[i]);
      blocks[i].sharpness = 0;
    }
    int64_t elapsed[2];
    for (int reference = 1; reference >= 0; --reference) {
      vpx_usec_timer timer;
      vpx_usec_timer_start(&timer);
      for (int run = 0; run < kRuns; ++run) {
        for (int i = 0; i < kNumBlocks; ++i) {
          int rate;
          Run(blocks[i], reference, 1, &rate, q, dq, c);
        }
      }
      vpx_usec_timer_mark(&timer);
      elapsed[reference] = vpx_usec_timer_elapsed(&timer);
    }
    printf("tx_size %d: reference %6d us, vp9_optimize_b %6d us (%.2fx)\n", tx,
           static_cast<int>(elapsed[1]), static_cast<int>(elapsed[0]),
           static_cast<double>(elapsed[1]) / elapsed[0]);
  }
}

}  // namespace

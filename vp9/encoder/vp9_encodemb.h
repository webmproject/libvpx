/*
 *  Copyright (c) 2010 The WebM project authors. All Rights Reserved.
 *
 *  Use of this source code is governed by a BSD-style license
 *  that can be found in the LICENSE file in the root of the source
 *  tree. An additional intellectual property rights grant can be found
 *  in the file PATENTS.  All contributing project authors may
 *  be found in the AUTHORS file in the root of the source tree.
 */

#ifndef VPX_VP9_ENCODER_VP9_ENCODEMB_H_
#define VPX_VP9_ENCODER_VP9_ENCODEMB_H_

#include <assert.h>
#include <string.h>

#include "./vpx_config.h"
#include "vpx_dsp/vpx_dsp_common.h"
#include "vpx_ports/bitops.h"
#include "vpx_ports/compiler_attributes.h"
#include "vp9/common/vp9_scan.h"
#include "vp9/encoder/vp9_block.h"

#ifdef __cplusplus
extern "C" {
#endif

// Helpers for the coefficient rate loops of vp9_optimize_b() and of the fast
// path of cost_coeffs() (vp9_rdopt.c) that only visit the nonzero coefficients
// of a block and account for the runs of zero coefficients in between in bulk.
//
// The rate of a zero coefficient at scan position c that follows a zero
// coefficient is token_costs[band(c)][1][ctx][ZERO_TOKEN], where ctx is the
// rounded average of the energy classes (token_cache[]) of its two neighbors.
// In every VP9 scan order the neighbors of the coefficient at raster position
// (r, c) are among its above (r - 1, c) and left (r, c - 1) coefficients
// (verified by VP9EncodeMbOptScanTest.ScanNeighborsAreAboveOrLeft in
// test/vp9_encodemb_opt_test.cc). So if a nonzero energy class is only ever
// assigned to a coefficient after flagging its right and below coefficients in
// a 'dirty' bitmap (vp9_flag_neighbor_users()), every unflagged zero
// coefficient has ctx == 0, and in band 5 a run of them costs
// token_costs[5][1][0][ZERO_TOKEN] each.

// Bitmap words covering every scan position of a 32x32 transform.
#define VP9_SCAN_MASK_WORDS ((MAX_SCAN_VALUE + 31) / 32)
// First scan position whose band is the last band (5) for the transform sizes
// using bulk zero run accounting (TX_16X16 and TX_32X32).
#define VP9_LAST_BAND_START 21
// Bulk zero run accounting is used for blocks with fewer than one nonzero
// coefficient out of VP9_SPARSE_BLOCK_RATIO up to the EOB, and for runs longer
// than VP9_MIN_BULK_ZERO_RUN within band 5.
#define VP9_SPARSE_BLOCK_RATIO 6
#define VP9_MIN_BULK_ZERO_RUN 4

// Sets token_cache[] (indexed by raster position) to energy class 0 for the
// whole transform block.
static INLINE void vp9_clear_token_cache(uint8_t *token_cache,
                                         TX_SIZE tx_size) {
  // Constant sizes let the compiler inline the stores.
  switch (tx_size) {
    case TX_4X4: memset(token_cache, 0, 16); break;
    case TX_8X8: memset(token_cache, 0, 64); break;
    case TX_16X16: memset(token_cache, 0, 256); break;
    default:
      assert(tx_size == TX_32X32);
      memset(token_cache, 0, 1024);
      break;
  }
}

// Stores the scan positions (< eob) of the nonzero coefficients in nz_list,
// in increasing order, and returns their number. 'iscan' (1-based inverse of
// 'scan') may be NULL.
static INLINE int vp9_collect_nonzero_coeffs(const tran_low_t *qcoeff,
                                             const int16_t *scan,
                                             const int16_t *iscan,
                                             TX_SIZE tx_size, int eob,
                                             int16_t *nz_list) {
  const int n = 16 << (tx_size << 1);
  int i, k = 0;
  if (iscan != NULL && tx_size == TX_32X32 && 4 * eob > n) {
    // For large 32x32 EOBs, find the nonzero coefficients in raster order, in
    // groups of 8 contiguous coefficients (most of which are all zero), and
    // sort them into scan order with a bitmap.
    uint32_t mask[VP9_SCAN_MASK_WORDS];
    int rc, w;
    memset(mask, 0, (n >> 5) * sizeof(mask[0]));
    for (rc = 0; rc < n; rc += 8) {
      tran_low_t any = 0;
      int j;
      for (j = 0; j < 8; j++) any |= qcoeff[rc + j];
      if (any) {
        for (j = 0; j < 8; j++) {
          const int pos = iscan[rc + j] - 1;
          const uint32_t bit = (qcoeff[rc + j] != 0) & (pos < eob);
          mask[pos >> 5] |= bit << (pos & 31);
        }
      }
    }
    for (w = 0; w < (n >> 5); w++) {
      uint32_t m = mask[w];
      while (m) {
        nz_list[k++] = (int16_t)((w << 5) + get_lsb(m));
        m &= m - 1;
      }
    }
    return k;
  }
  // Branch-free: nonzero coefficients are hard to predict.
  for (i = 0; i < eob; i++) {
    nz_list[k] = (int16_t)i;
    k += (qcoeff[scan[i]] != 0);
  }
  return k;
}

// Returns whether bulk zero run accounting should be used for a block.
static INLINE int vp9_use_bulk_zero_runs(TX_SIZE tx_size, int num_nonzero,
                                         int eob) {
  return tx_size >= TX_16X16 && num_nonzero * VP9_SPARSE_BLOCK_RATIO < eob;
}

// Flags the scan positions of the coefficients which have raster position rc
// as a neighbor, i.e. the right and below coefficients of rc, in dirty_mask.
// iscan[] holds 1-based scan positions. 'bwl' is the log2 of the transform
// width.
static INLINE void vp9_flag_neighbor_users(uint32_t *dirty_mask,
                                           const int16_t *iscan, int rc,
                                           int bwl) {
  const int bw = 1 << bwl;
  if ((rc & (bw - 1)) != bw - 1) {
    const int pos = iscan[rc + 1] - 1;
    dirty_mask[pos >> 5] |= 1u << (pos & 31);
  }
  if (rc < (bw << bwl) - bw) {
    const int pos = iscan[rc + bw] - 1;
    dirty_mask[pos >> 5] |= 1u << (pos & 31);
  }
}

// Returns the sum of token_costs[band(c)][1][ctx(c)][ZERO_TOKEN] over the scan
// positions c in [start, end), all of which must hold zero coefficients that
// follow a zero coefficient (c > 0). If dirty_mask is NULL every context is
// computed. Otherwise the coefficients at positions >= VP9_LAST_BAND_START
// (band 5) with ctx != 0 must be flagged in dirty_mask (see above), and only
// those have their context computed.
static VPX_FORCE_INLINE int64_t vp9_zero_run_rate(
    uint16_t (*const token_costs)[2][COEFF_CONTEXTS][VP9_TOKEN_COST_STRIDE],
    const uint8_t *band_translate, const int16_t *nb,
    const uint8_t *token_cache, const uint32_t *dirty_mask, int start,
    int end) {
  int64_t rate = 0;
  int c = start;
  assert(start > 0);
  if (dirty_mask != NULL) {
    const int lim = VPXMIN(end, VP9_LAST_BAND_START);
    for (; c < lim; c++) {
      rate += token_costs[band_translate[c]][1]
                         [get_coef_context(nb, token_cache, c)][ZERO_TOKEN];
    }
    if (c + VP9_MIN_BULK_ZERO_RUN < end) {
      uint16_t (*const zero_costs)[VP9_TOKEN_COST_STRIDE] = token_costs[5][1];
      const int64_t zero_cost_ctx0 = zero_costs[0][ZERO_TOKEN];
      const int w_end = (end - 1) >> 5;
      int w = c >> 5;
      uint32_t m = dirty_mask[w] & ~((1u << (c & 31)) - 1u);
      assert(band_translate[c] == 5);
      rate += zero_cost_ctx0 * (end - c);
      for (;;) {
        while (m) {
          const int j = (w << 5) + get_lsb(m);
          if (j >= end) break;
          m &= m - 1;
          rate +=
              (int64_t)
                  zero_costs[get_coef_context(nb, token_cache, j)][ZERO_TOKEN] -
              zero_cost_ctx0;
        }
        if (++w > w_end) break;
        m = dirty_mask[w];
      }
      return rate;
    }
  }
  for (; c < end; c++) {
    rate += token_costs[band_translate[c]][1]
                       [get_coef_context(nb, token_cache, c)][ZERO_TOKEN];
  }
  return rate;
}

struct encode_b_args {
  MACROBLOCK *x;
  int enable_trellis_opt;
  double trellis_opt_thresh;
  int *sse_calc_done;
  int64_t *sse;
  ENTROPY_CONTEXT *ta;
  ENTROPY_CONTEXT *tl;
  int8_t *skip;
  // Optional output for the token rate of the trellis-optimized block as
  // computed by cost_coeffs() (vp9_rdopt.c) with precise, i.e. non-fast,
  // coefficient costing, or -1 when the rate is unavailable. May be NULL if the
  // caller does not need the rate. See vp9_optimize_b().
  int *rate;
#if CONFIG_MISMATCH_DEBUG
  int mi_row;
  int mi_col;
  int output_enabled;
#endif
};

// Out-of-line non-empty block path for vp9_optimize_b(). Requires
// mb->plane[plane].eobs[block] > 0; callers should use vp9_optimize_b().
VPX_NOINLINE int vp9_optimize_b_nonzero(MACROBLOCK *mb, int plane, int block,
                                        TX_SIZE tx_size, int ctx, int *rate);

static INLINE int vp9_empty_block_rate(const MACROBLOCK *mb, int plane,
                                       TX_SIZE tx_size, int ctx) {
  const PLANE_TYPE plane_type = get_plane_type(plane);
  const int ref = is_inter_block(mb->e_mbd.mi[0]);
  assert(plane >= 0 && plane < MAX_MB_PLANE);
  assert(tx_size < TX_SIZES);
  assert(ctx >= 0 && ctx < BAND_COEFF_CONTEXTS(0));
  assert(get_band_translate(tx_size)[0] == 0);
  return (int)mb->token_costs[tx_size][plane_type][ref][0][0][ctx][EOB_TOKEN];
}

// Optimizes the quantized coefficients of `block` using trellis RDO and returns
// the final EOB position. If `rate` is non-NULL, `*rate` receives the token
// rate of the optimized block, equal to cost_coeffs() (vp9_rdopt.c) with
// precise, i.e. non-fast, coefficient costing, or -1 when the rate is
// unavailable because the post-EOB sharpness adjustment moved the final EOB.
static INLINE int vp9_optimize_b(MACROBLOCK *mb, int plane, int block,
                                 TX_SIZE tx_size, int ctx, int *rate) {
  assert(plane >= 0 && plane < MAX_MB_PLANE);
  if (mb->plane[plane].eobs[block] == 0) {
    if (rate) *rate = vp9_empty_block_rate(mb, plane, tx_size, ctx);
    return 0;
  }
  return vp9_optimize_b_nonzero(mb, plane, block, tx_size, ctx, rate);
}

void vp9_encode_sb(MACROBLOCK *x, BLOCK_SIZE bsize, int mi_row, int mi_col,
                   int output_enabled);
void vp9_encode_sby_pass1(MACROBLOCK *x, BLOCK_SIZE bsize);
void vp9_xform_quant_fp(MACROBLOCK *x, int plane, int block, int row, int col,
                        BLOCK_SIZE plane_bsize, TX_SIZE tx_size);
void vp9_xform_quant_dc(MACROBLOCK *x, int plane, int block, int row, int col,
                        BLOCK_SIZE plane_bsize, TX_SIZE tx_size);
void vp9_xform_quant(MACROBLOCK *x, int plane, int block, int row, int col,
                     BLOCK_SIZE plane_bsize, TX_SIZE tx_size);

void vp9_subtract_plane(MACROBLOCK *x, BLOCK_SIZE bsize, int plane);

void vp9_encode_block_intra(int plane, int block, int row, int col,
                            BLOCK_SIZE plane_bsize, TX_SIZE tx_size, void *arg);

void vp9_encode_intra_block_plane(MACROBLOCK *x, BLOCK_SIZE bsize, int plane,
                                  int enable_trellis_opt);

#ifdef __cplusplus
}  // extern "C"
#endif

#endif  // VPX_VP9_ENCODER_VP9_ENCODEMB_H_

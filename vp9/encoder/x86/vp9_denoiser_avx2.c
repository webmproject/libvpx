/*
 *  Copyright (c) 2026 The WebM project authors. All Rights Reserved.
 *
 *  Use of this source code is governed by a BSD-style license
 *  that can be found in the LICENSE file in the root of the source
 *  tree. An additional intellectual property rights grant can be found
 *  in the file PATENTS.  All contributing project authors may
 *  be found in the AUTHORS file in the root of the source tree.
 */

#include <immintrin.h>  // AVX2
#include <stddef.h>
#include <stdlib.h>

#include "./vp9_rtcd.h"
#include "./vpx_config.h"

#include "vpx/vpx_integer.h"
#include "vp9/common/vp9_reconinter.h"
#include "vp9/encoder/vp9_context_tree.h"
#include "vp9/encoder/vp9_denoiser.h"

// AVX2 version of vp9_denoiser_filter(). Bit-exact with
// vp9_denoiser_filter_sse2(), including the return value: every pixel is
// processed with the same per-byte operations, and the signed 8-bit saturating
// per-column accumulators keep the SSE2 grouping (one accumulator per column
// and per 16 rows):
//  - 32/64 wide blocks: each 256-bit accumulator byte is exactly one SSE2
//    accumulator byte.
//  - 16 wide blocks: two rows are processed per vector (even rows in the low,
//    odd rows in the high lane) and the two lanes are folded with a saturating
//    add at the end of every 16 (or 8) row group. The strong pass adjustments
//    are in [-8, 8], so no partial sum of up to 16 of them can saturate except
//    the full sum (+128), which saturates to +127 in any order. The weak pass
//    restarts from the folded accumulator in the low lane; its adjustments have
//    the opposite sign and a magnitude no larger than the strong pass
//    adjustment of the same pixel, so the partial sums stay in range and the
//    fold again equals the sequential SSE2 result.
//  - 8 wide blocks: four rows are processed per vector. At most 8 terms per
//    byte are accumulated per pass, so nothing can saturate and the grouping
//    is irrelevant.

typedef struct {
  __m256i k_0, k_4, k_8, k_16, l3, l32, l21;
} DenoiserConsts;

static VPX_FORCE_INLINE void init_consts(DenoiserConsts *const k,
                                         int increase_denoising,
                                         int motion_magnitude) {
  const int shift_inc =
      (increase_denoising && motion_magnitude <= MOTION_MAGNITUDE_THRESHOLD)
          ? 1
          : 0;
  k->k_0 = _mm256_setzero_si256();
  k->k_4 = _mm256_set1_epi8((int8_t)(4 + shift_inc));
  k->k_8 = _mm256_set1_epi8(8);
  k->k_16 = _mm256_set1_epi8(16);
  // Modify each level's adjustment according to motion_magnitude.
  k->l3 = _mm256_set1_epi8(
      (int8_t)((motion_magnitude <= MOTION_MAGNITUDE_THRESHOLD) ? 7 + shift_inc
                                                                : 6));
  // Difference between level 3 and level 2 is 2.
  k->l32 = _mm256_set1_epi8(2);
  // Difference between level 2 and level 1 is 1.
  k->l21 = _mm256_set1_epi8(1);
}

// Strong filter on 32 pixels. Returns the filtered pixels and updates acc_diff.
static VPX_FORCE_INLINE __m256i denoise_32_avx2(const __m256i *const v_sig,
                                                const __m256i *const v_mc,
                                                const DenoiserConsts *const k,
                                                __m256i *const acc_diff) {
  const __m256i pdiff = _mm256_subs_epu8(*v_mc, *v_sig);
  const __m256i ndiff = _mm256_subs_epu8(*v_sig, *v_mc);
  // Obtain the sign. FF if diff is negative.
  const __m256i diff_sign = _mm256_cmpeq_epi8(pdiff, k->k_0);
  // Clamp absolute difference to 16 to be used to get mask. Doing this
  // allows us to use _mm256_cmpgt_epi8, which operates on signed byte.
  const __m256i clamped_absdiff =
      _mm256_min_epu8(_mm256_or_si256(pdiff, ndiff), k->k_16);
  // Get masks for l2 l1 and l0 adjustments.
  const __m256i mask2 = _mm256_cmpgt_epi8(k->k_16, clamped_absdiff);
  const __m256i mask1 = _mm256_cmpgt_epi8(k->k_8, clamped_absdiff);
  const __m256i mask0 = _mm256_cmpgt_epi8(k->k_4, clamped_absdiff);
  // Get adjustments for l2, l1, and l0.
  const __m256i adj2 = _mm256_and_si256(mask2, k->l32);
  const __m256i adj1 = _mm256_and_si256(mask1, k->l21);
  const __m256i adj0 = _mm256_and_si256(mask0, clamped_absdiff);
  __m256i adj, padj, nadj, v_avg;

  // Combine the adjustments and get absolute adjustments.
  adj = _mm256_sub_epi8(k->l3, _mm256_add_epi8(adj2, adj1));
  adj = _mm256_andnot_si256(mask0, adj);
  adj = _mm256_or_si256(adj, adj0);

  // Restore the sign and get positive and negative adjustments.
  padj = _mm256_andnot_si256(diff_sign, adj);
  nadj = _mm256_and_si256(diff_sign, adj);

  // Calculate filtered value.
  v_avg = _mm256_adds_epu8(*v_sig, padj);
  v_avg = _mm256_subs_epu8(v_avg, nadj);

  // Adjustments <= 8, see the accumulator range notes above.
  *acc_diff = _mm256_adds_epi8(*acc_diff, padj);
  *acc_diff = _mm256_subs_epi8(*acc_diff, nadj);
  return v_avg;
}

// Weak filter on 32 pixels: moves v_avg towards v_sig by at most k_delta.
static VPX_FORCE_INLINE __m256i
denoise_adj_32_avx2(const __m256i *const v_sig, const __m256i *const v_mc,
                    const __m256i *const v_avg_in, const __m256i *const k_delta,
                    __m256i *const acc_diff) {
  const __m256i pdiff = _mm256_subs_epu8(*v_mc, *v_sig);
  const __m256i ndiff = _mm256_subs_epu8(*v_sig, *v_mc);
  // Obtain the sign. FF if diff is negative.
  const __m256i diff_sign = _mm256_cmpeq_epi8(pdiff, _mm256_setzero_si256());
  // Clamp absolute difference to delta to get the adjustment.
  const __m256i adj = _mm256_min_epu8(_mm256_or_si256(pdiff, ndiff), *k_delta);
  // Restore the sign and get positive and negative adjustments.
  const __m256i padj = _mm256_andnot_si256(diff_sign, adj);
  const __m256i nadj = _mm256_and_si256(diff_sign, adj);
  // Calculate filtered value.
  __m256i v_avg = _mm256_subs_epu8(*v_avg_in, padj);
  v_avg = _mm256_adds_epu8(v_avg, nadj);
  // Accumulate the adjustments.
  *acc_diff = _mm256_subs_epi8(*acc_diff, padj);
  *acc_diff = _mm256_adds_epi8(*acc_diff, nadj);
  return v_avg;
}

// Sum of the signed bytes of v.
static VPX_FORCE_INLINE int sum_bytes_128(const __m128i *const v) {
  const __m128i lo = _mm_srai_epi16(_mm_unpacklo_epi8(*v, *v), 8);
  const __m128i hi = _mm_srai_epi16(_mm_unpackhi_epi8(*v, *v), 8);
  __m128i s = _mm_madd_epi16(_mm_add_epi16(lo, hi), _mm_set1_epi16(1));
  s = _mm_add_epi32(s, _mm_srli_si128(s, 8));
  s = _mm_add_epi32(s, _mm_srli_si128(s, 4));
  return _mm_cvtsi128_si32(s);
}

static VPX_FORCE_INLINE int sum_bytes_256(const __m256i *const v) {
  const __m256i s16 =
      _mm256_add_epi16(_mm256_cvtepi8_epi16(_mm256_castsi256_si128(*v)),
                       _mm256_cvtepi8_epi16(_mm256_extracti128_si256(*v, 1)));
  const __m256i s32 = _mm256_madd_epi16(s16, _mm256_set1_epi16(1));
  __m128i s = _mm_add_epi32(_mm256_castsi256_si128(s32),
                            _mm256_extracti128_si256(s32, 1));
  s = _mm_add_epi32(s, _mm_srli_si128(s, 8));
  s = _mm_add_epi32(s, _mm_srli_si128(s, 4));
  return _mm_cvtsi128_si32(s);
}

// Returns the weak filter delta, or 0 if the strong filter result is accepted,
// or -1 if the block must be copied.
static VPX_FORCE_INLINE int get_delta(int sum_diff, BLOCK_SIZE bs,
                                      int increase_denoising) {
  const int sum_diff_thresh = total_adj_strong_thresh(bs, increase_denoising);
  int delta;
  if (abs(sum_diff) <= sum_diff_thresh) return 0;
  // The delta is set by the excess of absolute pixel diff over the threshold.
  delta = ((abs(sum_diff) - sum_diff_thresh) >> num_pels_log2_lookup[bs]) + 1;
  // Only apply the adjustment for max delta up to 3.
  return (delta < 4) ? delta : -1;
}

static VPX_FORCE_INLINE int final_decision(int sum_diff, BLOCK_SIZE bs,
                                           int increase_denoising) {
  return (abs(sum_diff) > total_adj_strong_thresh(bs, increase_denoising))
             ? COPY_BLOCK
             : FILTER_BLOCK;
}

// -----------------------------------------------------------------------------
// 32x16, 32x32, 32x64, 64x32 and 64x64 blocks.

static int denoiser_wide_avx2(const uint8_t *sig, int sig_stride,
                              const uint8_t *mc_avg, int mc_avg_stride,
                              uint8_t *avg, int avg_stride,
                              int increase_denoising, BLOCK_SIZE bs,
                              int motion_magnitude) {
  const int b_width = 4 << b_width_log2_lookup[bs];
  const int b_height = 4 << b_height_log2_lookup[bs];
  const int cols = b_width >> 5;
  // acc_diff[c][r >> 4] covers columns 32c .. 32c + 31 of rows r .. r + 15.
  __m256i acc_diff[2][4];
  DenoiserConsts k;
  int r, c, delta, sum_diff = 0;

  init_consts(&k, increase_denoising, motion_magnitude);
  for (r = 0; r < 4; ++r) {
    for (c = 0; c < 2; ++c) acc_diff[c][r] = _mm256_setzero_si256();
  }

  for (r = 0; r < b_height; ++r) {
    for (c = 0; c < cols; ++c) {
      __m256i *const acc = &acc_diff[c][r >> 4];
      const __m256i v_sig = _mm256_loadu_si256((const __m256i *)(sig + 32 * c));
      const __m256i v_mc =
          _mm256_loadu_si256((const __m256i *)(mc_avg + 32 * c));
      _mm256_storeu_si256((__m256i *)(avg + 32 * c),
                          denoise_32_avx2(&v_sig, &v_mc, &k, acc));
      if ((r & 15) == 15) sum_diff += sum_bytes_256(acc);
    }
    sig += sig_stride;
    mc_avg += mc_avg_stride;
    avg += avg_stride;
  }

  delta = get_delta(sum_diff, bs, increase_denoising);
  if (delta == 0) return FILTER_BLOCK;
  if (delta < 0) return COPY_BLOCK;

  {
    const __m256i k_delta = _mm256_set1_epi8((int8_t)delta);
    sig -= (ptrdiff_t)sig_stride * b_height;
    mc_avg -= (ptrdiff_t)mc_avg_stride * b_height;
    avg -= (ptrdiff_t)avg_stride * b_height;
    sum_diff = 0;
    for (r = 0; r < b_height; ++r) {
      for (c = 0; c < cols; ++c) {
        __m256i *const acc = &acc_diff[c][r >> 4];
        const __m256i v_sig =
            _mm256_loadu_si256((const __m256i *)(sig + 32 * c));
        const __m256i v_mc =
            _mm256_loadu_si256((const __m256i *)(mc_avg + 32 * c));
        const __m256i v_avg =
            _mm256_loadu_si256((const __m256i *)(avg + 32 * c));
        _mm256_storeu_si256(
            (__m256i *)(avg + 32 * c),
            denoise_adj_32_avx2(&v_sig, &v_mc, &v_avg, &k_delta, acc));
        if ((r & 15) == 15) sum_diff += sum_bytes_256(acc);
      }
      sig += sig_stride;
      mc_avg += mc_avg_stride;
      avg += avg_stride;
    }
  }
  return final_decision(sum_diff, bs, increase_denoising);
}

// -----------------------------------------------------------------------------
// 16x8, 16x16 and 16x32 blocks: rows r (low lane) and r + 1 (high lane).

static VPX_FORCE_INLINE __m256i load_16x2(const uint8_t *const p,
                                          const int stride) {
  return _mm256_inserti128_si256(
      _mm256_castsi128_si256(_mm_loadu_si128((const __m128i *)p)),
      _mm_loadu_si128((const __m128i *)(p + stride)), 1);
}

static VPX_FORCE_INLINE void store_16x2(uint8_t *const p, const int stride,
                                        const __m256i *const v) {
  _mm_storeu_si128((__m128i *)p, _mm256_castsi256_si128(*v));
  _mm_storeu_si128((__m128i *)(p + stride), _mm256_extracti128_si256(*v, 1));
}

static VPX_FORCE_INLINE __m128i fold_acc(const __m256i *const acc) {
  return _mm_adds_epi8(_mm256_castsi256_si128(*acc),
                       _mm256_extracti128_si256(*acc, 1));
}

static int denoiser_16_avx2(const uint8_t *sig, int sig_stride,
                            const uint8_t *mc_avg, int mc_avg_stride,
                            uint8_t *avg, int avg_stride,
                            int increase_denoising, BLOCK_SIZE bs,
                            int motion_magnitude) {
  const int b_height = 4 << b_height_log2_lookup[bs];
  // Rows per accumulator group (16, or 8 for BLOCK_16X8).
  const int group_rows = b_height < 16 ? b_height : 16;
  const int groups = b_height / group_rows;
  __m128i acc_diff[2];
  DenoiserConsts k;
  int g, r, delta, sum_diff = 0;

  init_consts(&k, increase_denoising, motion_magnitude);

  for (g = 0; g < groups; ++g) {
    __m256i acc = _mm256_setzero_si256();
    for (r = 0; r < group_rows; r += 2) {
      const __m256i v_sig = load_16x2(sig, sig_stride);
      const __m256i v_mc = load_16x2(mc_avg, mc_avg_stride);
      const __m256i res = denoise_32_avx2(&v_sig, &v_mc, &k, &acc);
      store_16x2(avg, avg_stride, &res);
      sig += 2 * sig_stride;
      mc_avg += 2 * mc_avg_stride;
      avg += 2 * avg_stride;
    }
    acc_diff[g] = fold_acc(&acc);
    sum_diff += sum_bytes_128(&acc_diff[g]);
  }

  delta = get_delta(sum_diff, bs, increase_denoising);
  if (delta == 0) return FILTER_BLOCK;
  if (delta < 0) return COPY_BLOCK;

  {
    const __m256i k_delta = _mm256_set1_epi8((int8_t)delta);
    sig -= (ptrdiff_t)sig_stride * b_height;
    mc_avg -= (ptrdiff_t)mc_avg_stride * b_height;
    avg -= (ptrdiff_t)avg_stride * b_height;
    sum_diff = 0;
    for (g = 0; g < groups; ++g) {
      // Continue from the strong pass accumulator, as the SSE2 code does.
      __m256i acc =
          _mm256_inserti128_si256(_mm256_setzero_si256(), acc_diff[g], 0);
      for (r = 0; r < group_rows; r += 2) {
        const __m256i v_sig = load_16x2(sig, sig_stride);
        const __m256i v_mc = load_16x2(mc_avg, mc_avg_stride);
        const __m256i v_avg = load_16x2(avg, avg_stride);
        const __m256i res =
            denoise_adj_32_avx2(&v_sig, &v_mc, &v_avg, &k_delta, &acc);
        store_16x2(avg, avg_stride, &res);
        sig += 2 * sig_stride;
        mc_avg += 2 * mc_avg_stride;
        avg += 2 * avg_stride;
      }
      {
        const __m128i folded = fold_acc(&acc);
        sum_diff += sum_bytes_128(&folded);
      }
    }
  }
  return final_decision(sum_diff, bs, increase_denoising);
}

// -----------------------------------------------------------------------------
// 8x8 and 8x16 blocks: four rows per vector.

static VPX_FORCE_INLINE __m256i load_8x4(const uint8_t *const p,
                                         const int stride) {
  const __m128i r0 = _mm_loadl_epi64((const __m128i *)(p + 0 * stride));
  const __m128i r1 = _mm_loadl_epi64((const __m128i *)(p + 1 * stride));
  const __m128i r2 = _mm_loadl_epi64((const __m128i *)(p + 2 * stride));
  const __m128i r3 = _mm_loadl_epi64((const __m128i *)(p + 3 * stride));
  return _mm256_inserti128_si256(
      _mm256_castsi128_si256(_mm_unpacklo_epi64(r0, r1)),
      _mm_unpacklo_epi64(r2, r3), 1);
}

static VPX_FORCE_INLINE void store_8x4(uint8_t *const p, const int stride,
                                       const __m256i *const v) {
  const __m128i lo = _mm256_castsi256_si128(*v);
  const __m128i hi = _mm256_extracti128_si256(*v, 1);
  _mm_storel_epi64((__m128i *)(p + 0 * stride), lo);
  _mm_storel_epi64((__m128i *)(p + 1 * stride), _mm_unpackhi_epi64(lo, lo));
  _mm_storel_epi64((__m128i *)(p + 2 * stride), hi);
  _mm_storel_epi64((__m128i *)(p + 3 * stride), _mm_unpackhi_epi64(hi, hi));
}

static int denoiser_8_avx2(const uint8_t *sig, int sig_stride,
                           const uint8_t *mc_avg, int mc_avg_stride,
                           uint8_t *avg, int avg_stride, int increase_denoising,
                           BLOCK_SIZE bs, int motion_magnitude) {
  const int b_height = 4 << b_height_log2_lookup[bs];
  __m256i acc = _mm256_setzero_si256();
  DenoiserConsts k;
  int r, delta;

  init_consts(&k, increase_denoising, motion_magnitude);

  for (r = 0; r < b_height; r += 4) {
    const __m256i v_sig = load_8x4(sig, sig_stride);
    const __m256i v_mc = load_8x4(mc_avg, mc_avg_stride);
    const __m256i res = denoise_32_avx2(&v_sig, &v_mc, &k, &acc);
    store_8x4(avg, avg_stride, &res);
    sig += 4 * sig_stride;
    mc_avg += 4 * mc_avg_stride;
    avg += 4 * avg_stride;
  }

  delta = get_delta(sum_bytes_256(&acc), bs, increase_denoising);
  if (delta == 0) return FILTER_BLOCK;
  if (delta < 0) return COPY_BLOCK;

  {
    const __m256i k_delta = _mm256_set1_epi8((int8_t)delta);
    sig -= (ptrdiff_t)sig_stride * b_height;
    mc_avg -= (ptrdiff_t)mc_avg_stride * b_height;
    avg -= (ptrdiff_t)avg_stride * b_height;
    for (r = 0; r < b_height; r += 4) {
      const __m256i v_sig = load_8x4(sig, sig_stride);
      const __m256i v_mc = load_8x4(mc_avg, mc_avg_stride);
      const __m256i v_avg = load_8x4(avg, avg_stride);
      const __m256i res =
          denoise_adj_32_avx2(&v_sig, &v_mc, &v_avg, &k_delta, &acc);
      store_8x4(avg, avg_stride, &res);
      sig += 4 * sig_stride;
      mc_avg += 4 * mc_avg_stride;
      avg += 4 * avg_stride;
    }
  }
  return final_decision(sum_bytes_256(&acc), bs, increase_denoising);
}

int vp9_denoiser_filter_avx2(const uint8_t *sig, int sig_stride,
                             const uint8_t *mc_avg, int mc_avg_stride,
                             uint8_t *avg, int avg_stride,
                             int increase_denoising, BLOCK_SIZE bs,
                             int motion_magnitude) {
  // Rank by frequency of the block type to have an early termination.
  if (bs == BLOCK_16X16 || bs == BLOCK_16X32 || bs == BLOCK_16X8) {
    return denoiser_16_avx2(sig, sig_stride, mc_avg, mc_avg_stride, avg,
                            avg_stride, increase_denoising, bs,
                            motion_magnitude);
  } else if (bs == BLOCK_32X32 || bs == BLOCK_64X64 || bs == BLOCK_32X16 ||
             bs == BLOCK_32X64 || bs == BLOCK_64X32) {
    return denoiser_wide_avx2(sig, sig_stride, mc_avg, mc_avg_stride, avg,
                              avg_stride, increase_denoising, bs,
                              motion_magnitude);
  } else if (bs == BLOCK_8X8 || bs == BLOCK_8X16) {
    return denoiser_8_avx2(sig, sig_stride, mc_avg, mc_avg_stride, avg,
                           avg_stride, increase_denoising, bs,
                           motion_magnitude);
  } else {
    return COPY_BLOCK;
  }
}

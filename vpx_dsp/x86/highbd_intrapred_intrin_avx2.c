/*
 *  Copyright (c) 2025 The WebM project authors. All Rights Reserved.
 *
 *  Use of this source code is governed by a BSD-style license
 *  that can be found in the LICENSE file in the root of the source
 *  tree. An additional intellectual property rights grant can be found
 *  in the file PATENTS.  All contributing project authors may
 *  be found in the AUTHORS file in the root of the source tree.
 */

#include <immintrin.h>

#include "./vpx_config.h"
#include "./vpx_dsp_rtcd.h"
#include "vpx/vpx_integer.h"

static INLINE __m256i avg3_epu16_avx2(const __m256i *x, const __m256i *y,
                                      const __m256i *z) {
  const __m256i one = _mm256_set1_epi16(1);
  const __m256i a = _mm256_avg_epu16(*x, *z);
  const __m256i b =
      _mm256_subs_epu16(a, _mm256_and_si256(_mm256_xor_si256(*x, *z), one));
  return _mm256_avg_epu16(b, *y);
}

/*
 palignr in AVX2 operates in-lane
 hi: hi_hi | hi_lo
 mid hi_lo | lo_hi
 lo: lo_hi | lo_lo
*/
#define ALIGNR_256(res, hi, lo, i)                       \
  do {                                                   \
    __m256i _mid = _mm256_permute2x128_si256(hi, lo, 3); \
    res = _mm256_alignr_epi8(_mid, lo, (i));             \
  } while (0)

#define ALIGNR_256_HI(res, hi, lo, i)                    \
  do {                                                   \
    __m256i _mid = _mm256_permute2x128_si256(hi, lo, 3); \
    res = _mm256_alignr_epi8(hi, _mid, (i));             \
  } while (0)

void vpx_highbd_d63_predictor_16x16_avx2(uint16_t *dst, ptrdiff_t stride,
                                         const uint16_t *above,
                                         const uint16_t *left, int bd) {
  const __m256i A = _mm256_loadu_si256((const __m256i *)above);
  // Replicate above[15] for right-edge extension
  const __m256i AR =
      _mm256_permute4x64_epi64(_mm256_shufflehi_epi16(A, 0xff), 0xff);

  __m256i B;
  ALIGNR_256(B, AR, A, 2);
  __m256i C;
  ALIGNR_256(C, AR, A, 4);

  __m256i avg2 = _mm256_avg_epu16(A, B);
  __m256i avg3 = avg3_epu16_avx2(&A, &B, &C);

  int i;
  (void)left;
  (void)bd;
  for (i = 0; i < 14; i += 2) {
    _mm256_storeu_si256((__m256i *)dst, avg2);
    dst += stride;

    _mm256_storeu_si256((__m256i *)dst, avg3);
    dst += stride;

    ALIGNR_256(avg2, AR, avg2, 2);
    ALIGNR_256(avg3, AR, avg3, 2);
  }
  _mm256_storeu_si256((__m256i *)dst, avg2);
  dst += stride;

  _mm256_storeu_si256((__m256i *)dst, avg3);
}

void vpx_highbd_d63_predictor_32x32_avx2(uint16_t *dst, ptrdiff_t stride,
                                         const uint16_t *above,
                                         const uint16_t *left, int bd) {
  (void)left;
  (void)bd;

  const __m256i A0 = _mm256_loadu_si256((const __m256i *)(above));  // 0..15
  const __m256i A1 =
      _mm256_loadu_si256((const __m256i *)(above + 16));  // 16..31

  // Replicate above[31] for right-edge extension
  const __m256i AR =
      _mm256_permute4x64_epi64(_mm256_shufflehi_epi16(A1, 0xff), 0xff);

  __m256i B0;
  ALIGNR_256(B0, A1, A0, 2);
  __m256i B1;
  ALIGNR_256(B1, AR, A1, 2);

  __m256i C0;
  ALIGNR_256(C0, A1, A0, 4);
  __m256i C1;
  ALIGNR_256(C1, AR, A1, 4);

  __m256i avg2_0 = _mm256_avg_epu16(A0, B0);
  __m256i avg2_1 = _mm256_avg_epu16(A1, B1);
  __m256i avg3_0 = avg3_epu16_avx2(&A0, &B0, &C0);
  __m256i avg3_1 = avg3_epu16_avx2(&A1, &B1, &C1);

  for (int i = 0; i < 30; i += 2) {
    _mm256_storeu_si256((__m256i *)dst, avg2_0);
    _mm256_storeu_si256((__m256i *)(dst + 16), avg2_1);
    dst += stride;

    _mm256_storeu_si256((__m256i *)dst, avg3_0);
    _mm256_storeu_si256((__m256i *)(dst + 16), avg3_1);
    dst += stride;

    ALIGNR_256(avg2_0, avg2_1, avg2_0, 2);
    ALIGNR_256(avg2_1, AR, avg2_1, 2);
    ALIGNR_256(avg3_0, avg3_1, avg3_0, 2);
    ALIGNR_256(avg3_1, AR, avg3_1, 2);
  }

  _mm256_storeu_si256((__m256i *)dst, avg2_0);
  _mm256_storeu_si256((__m256i *)(dst + 16), avg2_1);
  dst += stride;

  _mm256_storeu_si256((__m256i *)dst, avg3_0);
  _mm256_storeu_si256((__m256i *)(dst + 16), avg3_1);
}

static INLINE void d207_store_8x16_avx2(uint16_t **dst, const ptrdiff_t stride,
                                        const __m256i *ab, const __m256i *cd) {
  _mm256_storeu_si256((__m256i *)*dst, *ab);
  *dst += stride;

  __m256i shift;
  ALIGNR_256(shift, *cd, *ab, 4);
  _mm256_storeu_si256((__m256i *)*dst, shift);
  *dst += stride;

  ALIGNR_256(shift, *cd, *ab, 8);
  _mm256_storeu_si256((__m256i *)*dst, shift);
  *dst += stride;

  ALIGNR_256(shift, *cd, *ab, 12);
  _mm256_storeu_si256((__m256i *)*dst, shift);
  *dst += stride;

  shift = _mm256_permute2x128_si256(*cd, *ab, 3);
  _mm256_storeu_si256((__m256i *)*dst, shift);
  *dst += stride;

  ALIGNR_256_HI(shift, *cd, *ab, 4);
  _mm256_storeu_si256((__m256i *)*dst, shift);
  *dst += stride;

  ALIGNR_256_HI(shift, *cd, *ab, 8);
  _mm256_storeu_si256((__m256i *)*dst, shift);
  *dst += stride;

  ALIGNR_256_HI(shift, *cd, *ab, 12);
  _mm256_storeu_si256((__m256i *)*dst, shift);
  *dst += stride;
}

void vpx_highbd_d207_predictor_16x16_avx2(uint16_t *dst, ptrdiff_t stride,
                                          const uint16_t *above,
                                          const uint16_t *left, int bd) {
  const __m256i A = _mm256_loadu_si256((const __m256i *)left);
  const __m256i LR =
      _mm256_permute4x64_epi64(_mm256_shufflehi_epi16(A, 0xff), 0xff);

  __m256i B;
  ALIGNR_256(B, LR, A, 2);
  __m256i C;
  ALIGNR_256(C, LR, A, 4);

  const __m256i avg2 = _mm256_avg_epu16(A, B);
  const __m256i avg3 = avg3_epu16_avx2(&A, &B, &C);

  const __m256i out_ac = _mm256_unpacklo_epi16(avg2, avg3);
  const __m256i out_bd = _mm256_unpackhi_epi16(avg2, avg3);

  __m256i out_ab = _mm256_permute2x128_si256(out_ac, out_bd, 0x20);
  __m256i out_cd = _mm256_permute2x128_si256(out_ac, out_bd, 0x31);

  (void)above;
  (void)bd;

  d207_store_8x16_avx2(&dst, stride, &out_ab, &out_cd);
  d207_store_8x16_avx2(&dst, stride, &out_cd, &LR);
}

static INLINE void d207_store_8x32_avx2(uint16_t **dst, const ptrdiff_t stride,
                                        const __m256i *ab, const __m256i *cd,
                                        const __m256i *ef) {
  _mm256_storeu_si256((__m256i *)*dst, *ab);
  _mm256_storeu_si256((__m256i *)(*dst + 16), *cd);
  *dst += stride;

  __m256i ab_shift;
  __m256i cd_shift;

  ALIGNR_256(ab_shift, *cd, *ab, 4);
  ALIGNR_256(cd_shift, *ef, *cd, 4);
  _mm256_storeu_si256((__m256i *)*dst, ab_shift);
  _mm256_storeu_si256((__m256i *)(*dst + 16), cd_shift);
  *dst += stride;

  ALIGNR_256(ab_shift, *cd, *ab, 8);
  ALIGNR_256(cd_shift, *ef, *cd, 8);
  _mm256_storeu_si256((__m256i *)*dst, ab_shift);
  _mm256_storeu_si256((__m256i *)(*dst + 16), cd_shift);
  *dst += stride;

  ALIGNR_256(ab_shift, *cd, *ab, 12);
  ALIGNR_256(cd_shift, *ef, *cd, 12);
  _mm256_storeu_si256((__m256i *)*dst, ab_shift);
  _mm256_storeu_si256((__m256i *)(*dst + 16), cd_shift);
  *dst += stride;

  ab_shift = _mm256_permute2x128_si256(*cd, *ab, 3);
  cd_shift = _mm256_permute2x128_si256(*ef, *cd, 3);
  _mm256_storeu_si256((__m256i *)*dst, ab_shift);
  _mm256_storeu_si256((__m256i *)(*dst + 16), cd_shift);
  *dst += stride;

  ALIGNR_256_HI(ab_shift, *cd, *ab, 4);
  ALIGNR_256_HI(cd_shift, *ef, *cd, 4);
  _mm256_storeu_si256((__m256i *)*dst, ab_shift);
  _mm256_storeu_si256((__m256i *)(*dst + 16), cd_shift);
  *dst += stride;

  ALIGNR_256_HI(ab_shift, *cd, *ab, 8);
  ALIGNR_256_HI(cd_shift, *ef, *cd, 8);
  _mm256_storeu_si256((__m256i *)*dst, ab_shift);
  _mm256_storeu_si256((__m256i *)(*dst + 16), cd_shift);
  *dst += stride;

  ALIGNR_256_HI(ab_shift, *cd, *ab, 12);
  ALIGNR_256_HI(cd_shift, *ef, *cd, 12);
  _mm256_storeu_si256((__m256i *)*dst, ab_shift);
  _mm256_storeu_si256((__m256i *)(*dst + 16), cd_shift);
  *dst += stride;
}

void vpx_highbd_d207_predictor_32x32_avx2(uint16_t *dst, ptrdiff_t stride,
                                          const uint16_t *above,
                                          const uint16_t *left, int bd) {
  (void)above;
  (void)bd;

  const __m256i A0 = _mm256_loadu_si256((const __m256i *)left);  // 0..15
  const __m256i A1 =
      _mm256_loadu_si256((const __m256i *)(left + 16));  // 16..31

  const __m256i AR =
      _mm256_permute4x64_epi64(_mm256_shufflehi_epi16(A1, 0xff), 0xff);

  __m256i B0;
  ALIGNR_256(B0, A1, A0, 2);
  __m256i B1;
  ALIGNR_256(B1, AR, A1, 2);
  __m256i C0;
  ALIGNR_256(C0, A1, A0, 4);
  __m256i C1;
  ALIGNR_256(C1, AR, A1, 4);

  __m256i avg2_0 = _mm256_avg_epu16(A0, B0);
  __m256i avg2_1 = _mm256_avg_epu16(A1, B1);
  __m256i avg3_0 = avg3_epu16_avx2(&A0, &B0, &C0);
  __m256i avg3_1 = avg3_epu16_avx2(&A1, &B1, &C1);

  __m256i out_ac = _mm256_unpacklo_epi16(avg2_0, avg3_0);
  __m256i out_bd = _mm256_unpackhi_epi16(avg2_0, avg3_0);
  __m256i out_eg = _mm256_unpacklo_epi16(avg2_1, avg3_1);
  __m256i out_fh = _mm256_unpackhi_epi16(avg2_1, avg3_1);

  __m256i out_ab = _mm256_permute2x128_si256(out_ac, out_bd, 0x20);
  __m256i out_cd = _mm256_permute2x128_si256(out_ac, out_bd, 0x31);
  __m256i out_ef = _mm256_permute2x128_si256(out_eg, out_fh, 0x20);
  __m256i out_gh = _mm256_permute2x128_si256(out_eg, out_fh, 0x31);

  d207_store_8x32_avx2(&dst, stride, &out_ab, &out_cd, &out_ef);
  d207_store_8x32_avx2(&dst, stride, &out_cd, &out_ef, &out_gh);
  d207_store_8x32_avx2(&dst, stride, &out_ef, &out_gh, &AR);
  d207_store_8x32_avx2(&dst, stride, &out_gh, &AR, &AR);
}

// -----------------------------------------------------------------------------
// 16x16 and 32x32 predictors. One 256-bit register holds 16 pixels, i.e. a full
// 16x16 row or half of a 32x32 row.

#define PIXELS_PER_REG 16
// Number of pixels in a 128-bit lane.
#define PIXELS_PER_LANE 8
// Largest supported block size.
#define MAX_BS 32
// Maximum number of registers needed to hold a row.
#define MAX_REGS_PER_ROW (MAX_BS / PIXELS_PER_REG)
// Number of windows returned by get_windows().
#define NUM_WINDOWS (PIXELS_PER_LANE + 1)

// Selects [hi(a), lo(b)] with _mm256_permute2x128_si256().
#define PERM_HI_A_LO_B 0x21
// Selects [lo(a), lo(b)] with _mm256_permute2x128_si256().
#define PERM_LO_A_LO_B 0x20
// Selects [hi(a), hi(b)] with _mm256_permute2x128_si256().
#define PERM_HI_A_HI_B 0x31
// Selects [lo(a), hi(b)] with _mm256_permute2x128_si256().
#define PERM_LO_A_HI_B 0x30
// Swaps the 128-bit lanes with _mm256_permute4x64_epi64().
#define PERM4X64_SWAP_LANES 0x4e
// Reorders the 64-bit elements as 0, 2, 1, 3 with _mm256_permute4x64_epi64().
#define PERM4X64_0213 0xd8

static VPX_FORCE_INLINE void store_row(uint16_t *dst, int bs,
                                       const __m256i *row) {
  int c;
  for (c = 0; c < bs; c += PIXELS_PER_REG) {
    _mm256_storeu_si256((__m256i *)(dst + c), *row);
  }
}

static VPX_FORCE_INLINE void store_const_rows(uint16_t *dst, ptrdiff_t stride,
                                              int bs, const __m256i *row) {
  int r;
  for (r = 0; r < bs; r += 2) {
    store_row(dst, bs, row);
    store_row(dst + stride, bs, row);
    dst += 2 * stride;
  }
}

// Returns |bs| pixels summed into 16 lanes.
static VPX_FORCE_INLINE __m256i load_sum_lanes(const uint16_t *src, int bs) {
  __m256i sum = _mm256_loadu_si256((const __m256i *)src);
  int c;
  for (c = PIXELS_PER_REG; c < bs; c += PIXELS_PER_REG) {
    sum = _mm256_add_epi16(sum, _mm256_loadu_si256((const __m256i *)(src + c)));
  }
  return sum;
}

// Returns (sum of the lanes of |sum| + (count >> 1)) >> log2_count broadcast to
// all lanes, where count = 1 << log2_count. Each 16-bit lane of |sum| holds at
// most 4 12-bit pixels, so it does not overflow _mm256_madd_epi16().
static VPX_FORCE_INLINE __m256i dc_from_sum(const __m256i *sum,
                                            int log2_count) {
  const __m256i sum32 = _mm256_madd_epi16(*sum, _mm256_set1_epi16(1));
  __m128i s = _mm_add_epi32(_mm256_castsi256_si128(sum32),
                            _mm256_extracti128_si256(sum32, 1));
  s = _mm_add_epi32(s, _mm_srli_si128(s, 8));
  s = _mm_add_epi32(s, _mm_srli_si128(s, 4));
  s = _mm_add_epi32(s, _mm_cvtsi32_si128(1 << (log2_count - 1)));
  s = _mm_srl_epi32(s, _mm_cvtsi32_si128(log2_count));
  return _mm256_broadcastw_epi16(s);
}

static VPX_FORCE_INLINE void highbd_dc_predictor_avx2(uint16_t *dst,
                                                      ptrdiff_t stride, int bs,
                                                      int log2_bs,
                                                      const uint16_t *above,
                                                      const uint16_t *left) {
  const __m256i sum =
      _mm256_add_epi16(load_sum_lanes(above, bs), load_sum_lanes(left, bs));
  const __m256i dc = dc_from_sum(&sum, log2_bs + 1);
  store_const_rows(dst, stride, bs, &dc);
}

static VPX_FORCE_INLINE void highbd_dc_edge_predictor_avx2(
    uint16_t *dst, ptrdiff_t stride, int bs, int log2_bs,
    const uint16_t *edge) {
  const __m256i sum = load_sum_lanes(edge, bs);
  const __m256i dc = dc_from_sum(&sum, log2_bs);
  store_const_rows(dst, stride, bs, &dc);
}

static VPX_FORCE_INLINE void highbd_dc_128_predictor_avx2(uint16_t *dst,
                                                          ptrdiff_t stride,
                                                          int bs, int bd) {
  const __m256i dc = _mm256_set1_epi16((int16_t)(1 << (bd - 1)));
  store_const_rows(dst, stride, bs, &dc);
}

static VPX_FORCE_INLINE void highbd_v_predictor_avx2(uint16_t *dst,
                                                     ptrdiff_t stride, int bs,
                                                     const uint16_t *above) {
  __m256i row[MAX_REGS_PER_ROW];
  int r, c;
  for (c = 0; c < bs / PIXELS_PER_REG; ++c) {
    row[c] = _mm256_loadu_si256((const __m256i *)(above + c * PIXELS_PER_REG));
  }
  for (r = 0; r < bs; ++r) {
    for (c = 0; c < bs / PIXELS_PER_REG; ++c) {
      _mm256_storeu_si256((__m256i *)(dst + c * PIXELS_PER_REG), row[c]);
    }
    dst += stride;
  }
}

// Stores 4 rows of |bs| pixels; row r is filled with the 32-bit lane r of
// |pairs| (two copies of the same pixel).
static VPX_FORCE_INLINE void h_store_4_rows(uint16_t *dst, ptrdiff_t stride,
                                            int bs, const __m256i *pairs) {
  const __m256i row0 = _mm256_shuffle_epi32(*pairs, 0x00);
  const __m256i row1 = _mm256_shuffle_epi32(*pairs, 0x55);
  const __m256i row2 = _mm256_shuffle_epi32(*pairs, 0xaa);
  const __m256i row3 = _mm256_shuffle_epi32(*pairs, 0xff);
  store_row(dst, bs, &row0);
  store_row(dst + stride, bs, &row1);
  store_row(dst + 2 * stride, bs, &row2);
  store_row(dst + 3 * stride, bs, &row3);
}

static VPX_FORCE_INLINE void highbd_h_predictor_avx2(uint16_t *dst,
                                                     ptrdiff_t stride, int bs,
                                                     const uint16_t *left) {
  int r;
  for (r = 0; r < bs; r += PIXELS_PER_LANE) {
    // left[r, r + 8) in both lanes.
    const __m256i l = _mm256_broadcastsi128_si256(
        _mm_loadu_si128((const __m128i *)(left + r)));
    const __m256i pairs_lo = _mm256_unpacklo_epi16(l, l);
    const __m256i pairs_hi = _mm256_unpackhi_epi16(l, l);
    h_store_4_rows(dst, stride, bs, &pairs_lo);
    h_store_4_rows(dst + 4 * stride, stride, bs, &pairs_hi);
    dst += PIXELS_PER_LANE * stride;
  }
}

static VPX_FORCE_INLINE void highbd_tm_predictor_avx2(uint16_t *dst,
                                                      ptrdiff_t stride, int bs,
                                                      const uint16_t *above,
                                                      const uint16_t *left,
                                                      int bd) {
  // above[c] - above[-1] + left[r] lies in [-(2^bd - 1), 2 * (2^bd - 1)], which
  // fits in a signed 16-bit lane for bd <= 12.
  const __m256i top_left = _mm256_set1_epi16((int16_t)above[-1]);
  const __m256i max = _mm256_set1_epi16((int16_t)((1 << bd) - 1));
  const __m256i zero = _mm256_setzero_si256();
  __m256i diff[MAX_REGS_PER_ROW];
  int r, c;
  for (c = 0; c < bs / PIXELS_PER_REG; ++c) {
    diff[c] = _mm256_sub_epi16(
        _mm256_loadu_si256((const __m256i *)(above + c * PIXELS_PER_REG)),
        top_left);
  }
  for (r = 0; r < bs; ++r) {
    const __m256i l = _mm256_set1_epi16((int16_t)left[r]);
    for (c = 0; c < bs / PIXELS_PER_REG; ++c) {
      const __m256i sum = _mm256_add_epi16(diff[c], l);
      const __m256i row = _mm256_min_epi16(_mm256_max_epi16(sum, zero), max);
      _mm256_storeu_si256((__m256i *)(dst + c * PIXELS_PER_REG), row);
    }
    dst += stride;
  }
}

// The directional predictors below express every row as a 16-pixel window
// into a pixel sequence held as consecutive 128-bit chunks c[0], c[1], ...
// v[m] holds [c[m], c[m + 1]], so the window starting k pixels into c[m],
// 0 <= k <= 8, is formed from v[m] and v[m + 1] in a single in-lane alignr.

// Computes win[k] = seq[k, k + 16) for k in [0, 8], where seq = [lo(a), hi(a),
// hi(b)] and lo(b) == hi(a).
static VPX_FORCE_INLINE void get_windows(const __m256i *a, const __m256i *b,
                                         __m256i *win) {
  win[0] = *a;
  win[1] = _mm256_alignr_epi8(*b, *a, 2);
  win[2] = _mm256_alignr_epi8(*b, *a, 4);
  win[3] = _mm256_alignr_epi8(*b, *a, 6);
  win[4] = _mm256_alignr_epi8(*b, *a, 8);
  win[5] = _mm256_alignr_epi8(*b, *a, 10);
  win[6] = _mm256_alignr_epi8(*b, *a, 12);
  win[7] = _mm256_alignr_epi8(*b, *a, 14);
  win[8] = *b;
}

// Stores |num_rows| rows of |bs| pixels. Columns [16 * c, 16 * c + 16) of row r
// are the window starting (start + r * step) pixels into the chunk of v[2 * c].
static VPX_FORCE_INLINE void store_windows(uint16_t *dst, ptrdiff_t stride,
                                           int bs, const __m256i *v,
                                           int num_rows, int start, int step) {
  __m256i win[MAX_REGS_PER_ROW][NUM_WINDOWS];
  int r, c;
  for (c = 0; c < bs / PIXELS_PER_REG; ++c) {
    get_windows(&v[2 * c], &v[2 * c + 1], win[c]);
  }
  for (r = 0; r < num_rows; ++r) {
    for (c = 0; c < bs / PIXELS_PER_REG; ++c) {
      _mm256_storeu_si256((__m256i *)(dst + c * PIXELS_PER_REG),
                          win[c][start + r * step]);
    }
    dst += stride;
  }
}

static VPX_FORCE_INLINE __m256i reverse_epi16(const __m256i *x) {
  const __m256i reverse_lane =
      _mm256_setr_epi8(14, 15, 12, 13, 10, 11, 8, 9, 6, 7, 4, 5, 2, 3, 0, 1, 14,
                       15, 12, 13, 10, 11, 8, 9, 6, 7, 4, 5, 2, 3, 0, 1);
  return _mm256_permute4x64_epi64(_mm256_shuffle_epi8(*x, reverse_lane),
                                  PERM4X64_SWAP_LANES);
}

// Shifts [lo(a), hi(a)] right by 1 uint16_t (towards index 0), pulling the
// top lane from next[0].
static VPX_FORCE_INLINE __m256i shift_down_1_u16(const __m256i *a,
                                                 const __m256i *next) {
  const __m256i mid = _mm256_permute2x128_si256(*a, *next, PERM_HI_A_LO_B);
  return _mm256_alignr_epi8(mid, *a, 2);
}

// Computes top[i][k] = AVG3(above[16 * i + k - 1], above[16 * i + k],
// above[16 * i + k + 1]) for i < bs / 16 without reading past above[bs - 1].
// Top element top[bs - 1] is undefined and unused by d117/d135/d153.
static VPX_FORCE_INLINE void get_top_avg3(const uint16_t *above, int bs,
                                          __m256i *top) {
  const int n = bs / PIXELS_PER_REG;
  int i;
  for (i = 0; i < n; ++i) {
    const uint16_t *a = above + i * PIXELS_PER_REG;
    const __m256i x = _mm256_loadu_si256((const __m256i *)(a - 1));
    const __m256i y = _mm256_loadu_si256((const __m256i *)a);
    const __m256i z = (i + 1 < n) ? _mm256_loadu_si256((const __m256i *)(a + 1))
                                  : shift_down_1_u16(&y, &y);
    top[i] = avg3_epu16_avx2(&x, &y, &z);
  }
}

// Variant for d45: reads strictly above[0, bs) and extends above[bs - 1].
static VPX_FORCE_INLINE void get_top_avg3_d45(const uint16_t *above, int bs,
                                              __m256i *top) {
  const int n = bs / PIXELS_PER_REG;
  const __m256i above_right = _mm256_set1_epi16((int16_t)above[bs - 1]);
  __m256i y[MAX_REGS_PER_ROW];
  int i;
  for (i = 0; i < n; ++i) {
    y[i] = _mm256_loadu_si256((const __m256i *)(above + i * PIXELS_PER_REG));
  }
  for (i = 0; i < n; ++i) {
    const __m256i x =
        (i == 0) ? _mm256_alignr_epi8(
                       y[0], _mm256_permute2x128_si256(y[0], y[0], 0x08), 14)
                 : _mm256_loadu_si256(
                       (const __m256i *)(above + i * PIXELS_PER_REG - 1));
    const __m256i next = (i + 1 < n) ? y[i + 1] : above_right;
    const __m256i z = shift_down_1_u16(&y[i], &next);
    top[i] = avg3_epu16_avx2(&x, &y[i], &z);
  }
}

// With u = [left[bs - 1], ..., left[0], above[-1], above[0], ...], computes
// avg3[i][k] = AVG3(u[j], u[j + 1], u[j + 2]) and, if avg2 is not NULL,
// avg2[i][k] = AVG2(u[j], u[j + 1]), where j = 16 * i + k and i < bs / 16.
static VPX_FORCE_INLINE void get_left_avg(const uint16_t *above,
                                          const uint16_t *left, int bs,
                                          __m256i *avg3, __m256i *avg2) {
  const int n = bs / PIXELS_PER_REG;
  __m256i u[MAX_REGS_PER_ROW + 1];
  int i;
  for (i = 0; i < n; ++i) {
    const __m256i l = _mm256_loadu_si256(
        (const __m256i *)(left + bs - (i + 1) * PIXELS_PER_REG));
    u[i] = reverse_epi16(&l);
  }
  u[n] = _mm256_loadu_si256((const __m256i *)(above - 1));
  for (i = 0; i < n; ++i) {
    const __m256i mid =
        _mm256_permute2x128_si256(u[i], u[i + 1], PERM_HI_A_LO_B);
    const __m256i u1 = _mm256_alignr_epi8(mid, u[i], 2);
    const __m256i u2 = _mm256_alignr_epi8(mid, u[i], 4);
    avg3[i] = avg3_epu16_avx2(&u[i], &u1, &u2);
    if (avg2 != NULL) avg2[i] = _mm256_avg_epu16(u[i], u1);
  }
}

static VPX_FORCE_INLINE void highbd_d45_predictor_avx2(uint16_t *dst,
                                                       ptrdiff_t stride, int bs,
                                                       const uint16_t *above) {
  // Row r is row 0 shifted left by r pixels, filled with above[bs - 1], where
  // row 0 is [x[1], ..., x[bs - 1], above[bs - 1]] and
  // x[k] = AVG3(above[k - 1], above[k], above[k + 1]).
  const int n = bs / PIXELS_PER_REG;
  const __m256i above_right = _mm256_set1_epi16((int16_t)above[bs - 1]);
  __m256i x[MAX_REGS_PER_ROW];
  __m256i v[2 * MAX_REGS_PER_ROW + MAX_BS / PIXELS_PER_LANE - 1];
  int i;
  get_top_avg3_d45(above, bs, x);
  for (i = 0; i < n; ++i) {
    const __m256i next = (i + 1 < n) ? x[i + 1] : above_right;
    const __m256i mid = _mm256_permute2x128_si256(x[i], next, PERM_HI_A_LO_B);
    v[2 * i] = _mm256_alignr_epi8(mid, x[i], 2);
    v[2 * i + 1] = _mm256_alignr_epi8(next, mid, 2);
  }
  for (i = 2 * n; i < 2 * n + bs / PIXELS_PER_LANE - 1; ++i) {
    v[i] = above_right;
  }
  for (i = 0; i < bs / PIXELS_PER_LANE; ++i) {
    store_windows(dst, stride, bs, &v[i], PIXELS_PER_LANE, 0, 1);
    dst += PIXELS_PER_LANE * stride;
  }
}

static VPX_FORCE_INLINE void highbd_d117_predictor_avx2(uint16_t *dst,
                                                        ptrdiff_t stride,
                                                        int bs,
                                                        const uint16_t *above,
                                                        const uint16_t *left) {
  // Let col[r] = AVG3(left[r - 2], left[r - 1], left[r]), with left[-1] =
  // above[-1] and left[-2] = above[0]. Even rows 2k are
  // [col[2k - 1], col[2k - 3], ..., col[1], avg2_row[0, bs - k)] and odd rows
  // 2k + 1 are [col[2k], col[2k - 2], ..., col[2], col[0], avg3_row[0, ...)],
  // where avg2_row[c] = AVG2(above[c - 1], above[c]) and
  // avg3_row[c] = AVG3(above[c - 1], above[c], above[c + 1]).
  // The left border holds col[bs - 1], ..., col[1], col[0].
  const __m256i deinterleave_lane =
      _mm256_setr_epi8(0, 1, 4, 5, 8, 9, 12, 13, 2, 3, 6, 7, 10, 11, 14, 15, 0,
                       1, 4, 5, 8, 9, 12, 13, 2, 3, 6, 7, 10, 11, 14, 15);
  const int n = bs / PIXELS_PER_REG;
  __m256i border[MAX_REGS_PER_ROW];
  __m256i deint[MAX_REGS_PER_ROW];
  __m256i avg2_row[MAX_REGS_PER_ROW];
  __m256i avg3_row[MAX_REGS_PER_ROW];
  __m256i v_even[3 * MAX_REGS_PER_ROW - 1];
  __m256i v_odd[3 * MAX_REGS_PER_ROW - 1];
  int i;
  get_left_avg(above, left, bs, border, NULL);
  get_top_avg3(above, bs, avg3_row);
  for (i = 0; i < n; ++i) {
    const uint16_t *a = above + i * PIXELS_PER_REG;
    avg2_row[i] = _mm256_avg_epu16(_mm256_loadu_si256((const __m256i *)(a - 1)),
                                   _mm256_loadu_si256((const __m256i *)a));
    // [even pixels | odd pixels] of border[i].
    deint[i] = _mm256_permute4x64_epi64(
        _mm256_shuffle_epi8(border[i], deinterleave_lane), PERM4X64_0213);
  }
  // Even pixels of the left border followed by avg2_row; odd pixels of the
  // left border (ending with col[0]) followed by avg3_row.
  for (i = 0; i < n - 1; ++i) {
    v_even[i] =
        _mm256_permute2x128_si256(deint[i], deint[i + 1], PERM_LO_A_LO_B);
    v_odd[i] =
        _mm256_permute2x128_si256(deint[i], deint[i + 1], PERM_HI_A_HI_B);
  }
  v_even[n - 1] =
      _mm256_permute2x128_si256(deint[n - 1], avg2_row[0], PERM_LO_A_LO_B);
  v_odd[n - 1] =
      _mm256_permute2x128_si256(deint[n - 1], avg3_row[0], PERM_HI_A_LO_B);
  for (i = 0; i < n; ++i) {
    v_even[n + 2 * i] = avg2_row[i];
    v_odd[n + 2 * i] = avg3_row[i];
  }
  for (i = 0; i < n - 1; ++i) {
    v_even[n + 2 * i + 1] =
        _mm256_permute2x128_si256(avg2_row[i], avg2_row[i + 1], PERM_HI_A_LO_B);
    v_odd[n + 2 * i + 1] =
        _mm256_permute2x128_si256(avg3_row[i], avg3_row[i + 1], PERM_HI_A_LO_B);
  }
  for (i = 0; i < n; ++i) {
    store_windows(dst, 2 * stride, bs, &v_even[n - 1 - i], PIXELS_PER_LANE,
                  PIXELS_PER_LANE, -1);
    store_windows(dst + stride, 2 * stride, bs, &v_odd[n - 1 - i],
                  PIXELS_PER_LANE, PIXELS_PER_LANE - 1, -1);
    dst += 2 * PIXELS_PER_LANE * stride;
  }
}

static VPX_FORCE_INLINE void highbd_d135_predictor_avx2(uint16_t *dst,
                                                        ptrdiff_t stride,
                                                        int bs,
                                                        const uint16_t *above,
                                                        const uint16_t *left) {
  // Row r is border[bs - 1 - r, 2 * bs - 1 - r), where border is the left
  // border (bs pixels, ending with AVG3(left[0], above[-1], above[0])) followed
  // by AVG3(above[c - 1], above[c], above[c + 1]).
  const int n = bs / PIXELS_PER_REG;
  __m256i border[2 * MAX_REGS_PER_ROW];
  __m256i v[4 * MAX_REGS_PER_ROW - 1];
  int i;
  get_left_avg(above, left, bs, border, NULL);
  get_top_avg3(above, bs, border + n);
  for (i = 0; i < 2 * n; ++i) {
    v[2 * i] = border[i];
    if (i + 1 < 2 * n) {
      v[2 * i + 1] =
          _mm256_permute2x128_si256(border[i], border[i + 1], PERM_HI_A_LO_B);
    }
  }
  for (i = 0; i < bs / PIXELS_PER_LANE; ++i) {
    store_windows(dst, stride, bs, &v[bs / PIXELS_PER_LANE - 1 - i],
                  PIXELS_PER_LANE, PIXELS_PER_LANE - 1, -1);
    dst += PIXELS_PER_LANE * stride;
  }
}

static VPX_FORCE_INLINE void highbd_d153_predictor_avx2(uint16_t *dst,
                                                        ptrdiff_t stride,
                                                        int bs,
                                                        const uint16_t *above,
                                                        const uint16_t *left) {
  // Row r is seq[2 * (bs - 1 - r), ...), where seq interleaves the left border
  // AVG2 and AVG3 values (pairs ordered from left[bs - 1] up to the top-left
  // corner), followed by AVG3(above[c - 1], above[c], above[c + 1]).
  const int n = bs / PIXELS_PER_REG;
  // Number of rows produced from one pair of chunks.
  const int rows_per_chunk = PIXELS_PER_LANE / 2;
  __m256i avg3[MAX_REGS_PER_ROW];
  __m256i avg2[MAX_REGS_PER_ROW];
  __m256i top[MAX_REGS_PER_ROW];
  __m256i v[6 * MAX_REGS_PER_ROW - 1];
  int i;
  get_left_avg(above, left, bs, avg3, avg2);
  get_top_avg3(above, bs, top);
  for (i = 0; i < n; ++i) {
    // lo = [chunk 4i, chunk 4i + 2], hi = [chunk 4i + 1, chunk 4i + 3].
    const __m256i lo = _mm256_unpacklo_epi16(avg2[i], avg3[i]);
    const __m256i hi = _mm256_unpackhi_epi16(avg2[i], avg3[i]);
    const __m256i next =
        (i + 1 < n) ? _mm256_unpacklo_epi16(avg2[i + 1], avg3[i + 1]) : top[0];
    v[4 * i] = _mm256_permute2x128_si256(lo, hi, PERM_LO_A_LO_B);
    v[4 * i + 1] = _mm256_permute2x128_si256(hi, lo, PERM_LO_A_HI_B);
    v[4 * i + 2] = _mm256_permute2x128_si256(lo, hi, PERM_HI_A_HI_B);
    v[4 * i + 3] = _mm256_permute2x128_si256(hi, next, PERM_HI_A_LO_B);
  }
  for (i = 0; i < n; ++i) {
    v[4 * n + 2 * i] = top[i];
    if (i + 1 < n) {
      v[4 * n + 2 * i + 1] =
          _mm256_permute2x128_si256(top[i], top[i + 1], PERM_HI_A_LO_B);
    }
  }
  for (i = 0; i < bs / rows_per_chunk; ++i) {
    store_windows(dst, stride, bs, &v[bs / rows_per_chunk - 1 - i],
                  rows_per_chunk, PIXELS_PER_LANE - 2, -2);
    dst += rows_per_chunk * stride;
  }
}

#define HIGHBD_INTRA_PRED_AVX2(bs, log2_bs)                          \
  void vpx_highbd_dc_predictor_##bs##x##bs##_avx2(                   \
      uint16_t *dst, ptrdiff_t stride, const uint16_t *above,        \
      const uint16_t *left, int bd) {                                \
    (void)bd;                                                        \
    highbd_dc_predictor_avx2(dst, stride, bs, log2_bs, above, left); \
  }                                                                  \
  void vpx_highbd_dc_top_predictor_##bs##x##bs##_avx2(               \
      uint16_t *dst, ptrdiff_t stride, const uint16_t *above,        \
      const uint16_t *left, int bd) {                                \
    (void)left;                                                      \
    (void)bd;                                                        \
    highbd_dc_edge_predictor_avx2(dst, stride, bs, log2_bs, above);  \
  }                                                                  \
  void vpx_highbd_dc_left_predictor_##bs##x##bs##_avx2(              \
      uint16_t *dst, ptrdiff_t stride, const uint16_t *above,        \
      const uint16_t *left, int bd) {                                \
    (void)above;                                                     \
    (void)bd;                                                        \
    highbd_dc_edge_predictor_avx2(dst, stride, bs, log2_bs, left);   \
  }                                                                  \
  void vpx_highbd_h_predictor_##bs##x##bs##_avx2(                    \
      uint16_t *dst, ptrdiff_t stride, const uint16_t *above,        \
      const uint16_t *left, int bd) {                                \
    (void)above;                                                     \
    (void)bd;                                                        \
    highbd_h_predictor_avx2(dst, stride, bs, left);                  \
  }                                                                  \
  void vpx_highbd_tm_predictor_##bs##x##bs##_avx2(                   \
      uint16_t *dst, ptrdiff_t stride, const uint16_t *above,        \
      const uint16_t *left, int bd) {                                \
    highbd_tm_predictor_avx2(dst, stride, bs, above, left, bd);      \
  }                                                                  \
  void vpx_highbd_d45_predictor_##bs##x##bs##_avx2(                  \
      uint16_t *dst, ptrdiff_t stride, const uint16_t *above,        \
      const uint16_t *left, int bd) {                                \
    (void)left;                                                      \
    (void)bd;                                                        \
    highbd_d45_predictor_avx2(dst, stride, bs, above);               \
  }                                                                  \
  void vpx_highbd_d117_predictor_##bs##x##bs##_avx2(                 \
      uint16_t *dst, ptrdiff_t stride, const uint16_t *above,        \
      const uint16_t *left, int bd) {                                \
    (void)bd;                                                        \
    highbd_d117_predictor_avx2(dst, stride, bs, above, left);        \
  }                                                                  \
  void vpx_highbd_d135_predictor_##bs##x##bs##_avx2(                 \
      uint16_t *dst, ptrdiff_t stride, const uint16_t *above,        \
      const uint16_t *left, int bd) {                                \
    (void)bd;                                                        \
    highbd_d135_predictor_avx2(dst, stride, bs, above, left);        \
  }                                                                  \
  void vpx_highbd_d153_predictor_##bs##x##bs##_avx2(                 \
      uint16_t *dst, ptrdiff_t stride, const uint16_t *above,        \
      const uint16_t *left, int bd) {                                \
    (void)bd;                                                        \
    highbd_d153_predictor_avx2(dst, stride, bs, above, left);        \
  }

HIGHBD_INTRA_PRED_AVX2(16, 4)
HIGHBD_INTRA_PRED_AVX2(32, 5)

// The 16x16 dc_128 and v predictors are store bound and not faster than SSE2.
void vpx_highbd_dc_128_predictor_32x32_avx2(uint16_t *dst, ptrdiff_t stride,
                                            const uint16_t *above,
                                            const uint16_t *left, int bd) {
  (void)above;
  (void)left;
  highbd_dc_128_predictor_avx2(dst, stride, 32, bd);
}

void vpx_highbd_v_predictor_32x32_avx2(uint16_t *dst, ptrdiff_t stride,
                                       const uint16_t *above,
                                       const uint16_t *left, int bd) {
  (void)left;
  (void)bd;
  highbd_v_predictor_avx2(dst, stride, 32, above);
}

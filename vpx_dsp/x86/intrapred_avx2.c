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

#include "./vpx_config.h"
#include "./vpx_dsp_rtcd.h"
#include "vpx/vpx_integer.h"

static INLINE __m256i combine_128(const __m128i lo, const __m128i hi) {
  return _mm256_inserti128_si256(_mm256_castsi128_si256(lo), hi, 1);
}

// Duplicates 16 bytes into both 128-bit lanes.
static INLINE __m256i loadu_dup_128(const uint8_t *p) {
  const __m128i v = _mm_loadu_si128((const __m128i *)p);
  return combine_128(v, v);
}

// -----------------------------------------------------------------------------
// TM: clip(left[r] + above[c] - above[-1]) is computed in 8 bits as
// left[r] +sat max(above[c] - above[-1], 0) -sat max(above[-1] - above[c], 0),
// at most one of which is non-zero.

void vpx_tm_predictor_16x16_avx2(uint8_t *dst, ptrdiff_t stride,
                                 const uint8_t *above, const uint8_t *left) {
  const __m256i top_left = _mm256_set1_epi8((int8_t)above[-1]);
  const __m256i a = loadu_dup_128(above);
  const __m256i pos = _mm256_subs_epu8(a, top_left);
  const __m256i neg = _mm256_subs_epu8(top_left, a);
  const __m256i l = loadu_dup_128(left);
  const __m256i two = _mm256_set1_epi8(2);
  // Two rows per iteration: row r in the low lane, row r + 1 in the high lane.
  __m256i index = combine_128(_mm_setzero_si128(), _mm_set1_epi8(1));
  int r;
  for (r = 0; r < 16; r += 2) {
    const __m256i row = _mm256_subs_epu8(
        _mm256_adds_epu8(_mm256_shuffle_epi8(l, index), pos), neg);
    _mm_storeu_si128((__m128i *)(dst + r * stride),
                     _mm256_castsi256_si128(row));
    _mm_storeu_si128((__m128i *)(dst + (r + 1) * stride),
                     _mm256_extracti128_si256(row, 1));
    index = _mm256_add_epi8(index, two);
  }
}

void vpx_tm_predictor_32x32_avx2(uint8_t *dst, ptrdiff_t stride,
                                 const uint8_t *above, const uint8_t *left) {
  const __m256i top_left = _mm256_set1_epi8((int8_t)above[-1]);
  const __m256i a = _mm256_loadu_si256((const __m256i *)above);
  const __m256i pos = _mm256_subs_epu8(a, top_left);
  const __m256i neg = _mm256_subs_epu8(top_left, a);
  const __m256i one = _mm256_set1_epi8(1);
  int i, r;
  for (i = 0; i < 32; i += 16) {
    const __m256i l = loadu_dup_128(left + i);
    __m256i index = _mm256_setzero_si256();
    for (r = 0; r < 16; ++r) {
      const __m256i row = _mm256_subs_epu8(
          _mm256_adds_epu8(_mm256_shuffle_epi8(l, index), pos), neg);
      _mm256_storeu_si256((__m256i *)(dst + (i + r) * stride), row);
      index = _mm256_add_epi8(index, one);
    }
  }
}

// Exact (x + 2*y + z + 2) >> 2 without 16-bit widening:
// avg(avg(x, z) - ((x ^ z) & 1), y).
static INLINE __m256i avg3_epu8_avx2(__m256i x, __m256i y, __m256i z) {
  const __m256i one = _mm256_set1_epi8(1);
  const __m256i a = _mm256_avg_epu8(x, z);
  const __m256i b =
      _mm256_subs_epu8(a, _mm256_and_si256(_mm256_xor_si256(x, z), one));
  return _mm256_avg_epu8(b, y);
}

static INLINE __m256i rev32_epu8_avx2(__m256i v) {
  const __m256i sh =
      _mm256_setr_epi8(15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0, 15,
                       14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0);
  const __m256i r = _mm256_shuffle_epi8(v, sh);
  return _mm256_permute2x128_si256(r, r, 0x01);
}

static INLINE void d135_border_32x32_avx2(const __m256i a_m1, const __m256i a_0,
                                          const uint8_t *left, __m256i *b_lo,
                                          __m256i *b_hi) {
  const __m256i l_rev =
      rev32_epu8_avx2(_mm256_loadu_si256((const __m256i *)left));
  const __m256i mid_s = _mm256_permute2x128_si256(a_m1, l_rev, 0x03);
  *b_lo = avg3_epu8_avx2(l_rev, _mm256_alignr_epi8(mid_s, l_rev, 1),
                         _mm256_alignr_epi8(mid_s, l_rev, 2));

  const __m256i mid_a =
      _mm256_permute2x128_si256(_mm256_setzero_si256(), a_0, 0x03);
  *b_hi = avg3_epu8_avx2(a_m1, a_0, _mm256_alignr_epi8(mid_a, a_0, 1));
}

void vpx_d117_predictor_32x32_avx2(uint8_t *dst, ptrdiff_t stride,
                                   const uint8_t *above, const uint8_t *left) {
  const __m256i sh_even = _mm256_setr_epi8(
      -1, -1, -1, -1, -1, -1, -1, -1, -1, 2, 4, 6, 8, 10, 12, 14, 0, 2, 4, 6, 8,
      10, 12, 14, -1, -1, -1, -1, -1, -1, -1, -1);
  const __m256i sh_odd = _mm256_setr_epi8(
      -1, -1, -1, -1, -1, -1, -1, -1, 1, 3, 5, 7, 9, 11, 13, 15, 1, 3, 5, 7, 9,
      11, 13, -1, -1, -1, -1, -1, -1, -1, -1, -1);

  const __m256i a_m1 = _mm256_loadu_si256((const __m256i *)(above - 1));
  const __m256i a_0 = _mm256_loadu_si256((const __m256i *)above);
  const __m256i row0 = _mm256_avg_epu8(a_m1, a_0);

  __m256i b_lo, b_hi;
  d135_border_32x32_avx2(a_m1, a_0, left, &b_lo, &b_hi);
  const __m256i mid_b = _mm256_permute2x128_si256(b_hi, b_lo, 0x03);
  const __m256i row1 = _mm256_alignr_epi8(b_hi, mid_b, 15);

  // De-interleave b_lo[1..30] = [c31..c2] into 15-byte prepend lanes.
  const __m256i e_v = _mm256_shuffle_epi8(b_lo, sh_even);
  const __m256i o_v = _mm256_shuffle_epi8(b_lo, sh_odd);
  const __m128i even_prep = _mm_alignr_epi8(_mm256_extracti128_si256(e_v, 1),
                                            _mm256_castsi256_si128(e_v), 8);
  const __m128i odd_prep = _mm_alignr_epi8(_mm256_extracti128_si256(o_v, 1),
                                           _mm256_castsi256_si128(o_v), 7);

  // [row_lo | prep] lets one vpalignr(row, base, 16 - k) produce all 32 bytes.
  const __m256i even_base =
      combine_128(even_prep, _mm256_castsi256_si128(row0));
  const __m256i odd_base = combine_128(odd_prep, _mm256_castsi256_si128(row1));

  _mm256_storeu_si256((__m256i *)(dst + 0 * stride), row0);
  _mm256_storeu_si256((__m256i *)(dst + 1 * stride), row1);
  _mm256_storeu_si256((__m256i *)(dst + 2 * stride),
                      _mm256_alignr_epi8(row0, even_base, 15));
  _mm256_storeu_si256((__m256i *)(dst + 3 * stride),
                      _mm256_alignr_epi8(row1, odd_base, 15));
  _mm256_storeu_si256((__m256i *)(dst + 4 * stride),
                      _mm256_alignr_epi8(row0, even_base, 14));
  _mm256_storeu_si256((__m256i *)(dst + 5 * stride),
                      _mm256_alignr_epi8(row1, odd_base, 14));
  _mm256_storeu_si256((__m256i *)(dst + 6 * stride),
                      _mm256_alignr_epi8(row0, even_base, 13));
  _mm256_storeu_si256((__m256i *)(dst + 7 * stride),
                      _mm256_alignr_epi8(row1, odd_base, 13));
  _mm256_storeu_si256((__m256i *)(dst + 8 * stride),
                      _mm256_alignr_epi8(row0, even_base, 12));
  _mm256_storeu_si256((__m256i *)(dst + 9 * stride),
                      _mm256_alignr_epi8(row1, odd_base, 12));
  _mm256_storeu_si256((__m256i *)(dst + 10 * stride),
                      _mm256_alignr_epi8(row0, even_base, 11));
  _mm256_storeu_si256((__m256i *)(dst + 11 * stride),
                      _mm256_alignr_epi8(row1, odd_base, 11));
  _mm256_storeu_si256((__m256i *)(dst + 12 * stride),
                      _mm256_alignr_epi8(row0, even_base, 10));
  _mm256_storeu_si256((__m256i *)(dst + 13 * stride),
                      _mm256_alignr_epi8(row1, odd_base, 10));
  _mm256_storeu_si256((__m256i *)(dst + 14 * stride),
                      _mm256_alignr_epi8(row0, even_base, 9));
  _mm256_storeu_si256((__m256i *)(dst + 15 * stride),
                      _mm256_alignr_epi8(row1, odd_base, 9));
  _mm256_storeu_si256((__m256i *)(dst + 16 * stride),
                      _mm256_alignr_epi8(row0, even_base, 8));
  _mm256_storeu_si256((__m256i *)(dst + 17 * stride),
                      _mm256_alignr_epi8(row1, odd_base, 8));
  _mm256_storeu_si256((__m256i *)(dst + 18 * stride),
                      _mm256_alignr_epi8(row0, even_base, 7));
  _mm256_storeu_si256((__m256i *)(dst + 19 * stride),
                      _mm256_alignr_epi8(row1, odd_base, 7));
  _mm256_storeu_si256((__m256i *)(dst + 20 * stride),
                      _mm256_alignr_epi8(row0, even_base, 6));
  _mm256_storeu_si256((__m256i *)(dst + 21 * stride),
                      _mm256_alignr_epi8(row1, odd_base, 6));
  _mm256_storeu_si256((__m256i *)(dst + 22 * stride),
                      _mm256_alignr_epi8(row0, even_base, 5));
  _mm256_storeu_si256((__m256i *)(dst + 23 * stride),
                      _mm256_alignr_epi8(row1, odd_base, 5));
  _mm256_storeu_si256((__m256i *)(dst + 24 * stride),
                      _mm256_alignr_epi8(row0, even_base, 4));
  _mm256_storeu_si256((__m256i *)(dst + 25 * stride),
                      _mm256_alignr_epi8(row1, odd_base, 4));
  _mm256_storeu_si256((__m256i *)(dst + 26 * stride),
                      _mm256_alignr_epi8(row0, even_base, 3));
  _mm256_storeu_si256((__m256i *)(dst + 27 * stride),
                      _mm256_alignr_epi8(row1, odd_base, 3));
  _mm256_storeu_si256((__m256i *)(dst + 28 * stride),
                      _mm256_alignr_epi8(row0, even_base, 2));
  _mm256_storeu_si256((__m256i *)(dst + 29 * stride),
                      _mm256_alignr_epi8(row1, odd_base, 2));
  _mm256_storeu_si256((__m256i *)(dst + 30 * stride),
                      _mm256_alignr_epi8(row0, even_base, 1));
  _mm256_storeu_si256((__m256i *)(dst + 31 * stride),
                      _mm256_alignr_epi8(row1, odd_base, 1));
}

void vpx_d135_predictor_32x32_avx2(uint8_t *dst, ptrdiff_t stride,
                                   const uint8_t *above, const uint8_t *left) {
  const __m256i a_m1 = _mm256_loadu_si256((const __m256i *)(above - 1));
  const __m256i a_0 = _mm256_loadu_si256((const __m256i *)above);

  __m256i b_lo, b_hi;
  d135_border_32x32_avx2(a_m1, a_0, left, &b_lo, &b_hi);
  const __m256i mid_b = _mm256_permute2x128_si256(b_hi, b_lo, 0x03);

  _mm256_storeu_si256((__m256i *)(dst + 0 * stride),
                      _mm256_alignr_epi8(b_hi, mid_b, 15));
  _mm256_storeu_si256((__m256i *)(dst + 1 * stride),
                      _mm256_alignr_epi8(b_hi, mid_b, 14));
  _mm256_storeu_si256((__m256i *)(dst + 2 * stride),
                      _mm256_alignr_epi8(b_hi, mid_b, 13));
  _mm256_storeu_si256((__m256i *)(dst + 3 * stride),
                      _mm256_alignr_epi8(b_hi, mid_b, 12));
  _mm256_storeu_si256((__m256i *)(dst + 4 * stride),
                      _mm256_alignr_epi8(b_hi, mid_b, 11));
  _mm256_storeu_si256((__m256i *)(dst + 5 * stride),
                      _mm256_alignr_epi8(b_hi, mid_b, 10));
  _mm256_storeu_si256((__m256i *)(dst + 6 * stride),
                      _mm256_alignr_epi8(b_hi, mid_b, 9));
  _mm256_storeu_si256((__m256i *)(dst + 7 * stride),
                      _mm256_alignr_epi8(b_hi, mid_b, 8));
  _mm256_storeu_si256((__m256i *)(dst + 8 * stride),
                      _mm256_alignr_epi8(b_hi, mid_b, 7));
  _mm256_storeu_si256((__m256i *)(dst + 9 * stride),
                      _mm256_alignr_epi8(b_hi, mid_b, 6));
  _mm256_storeu_si256((__m256i *)(dst + 10 * stride),
                      _mm256_alignr_epi8(b_hi, mid_b, 5));
  _mm256_storeu_si256((__m256i *)(dst + 11 * stride),
                      _mm256_alignr_epi8(b_hi, mid_b, 4));
  _mm256_storeu_si256((__m256i *)(dst + 12 * stride),
                      _mm256_alignr_epi8(b_hi, mid_b, 3));
  _mm256_storeu_si256((__m256i *)(dst + 13 * stride),
                      _mm256_alignr_epi8(b_hi, mid_b, 2));
  _mm256_storeu_si256((__m256i *)(dst + 14 * stride),
                      _mm256_alignr_epi8(b_hi, mid_b, 1));
  _mm256_storeu_si256((__m256i *)(dst + 15 * stride), mid_b);

  _mm256_storeu_si256((__m256i *)(dst + 16 * stride),
                      _mm256_alignr_epi8(mid_b, b_lo, 15));
  _mm256_storeu_si256((__m256i *)(dst + 17 * stride),
                      _mm256_alignr_epi8(mid_b, b_lo, 14));
  _mm256_storeu_si256((__m256i *)(dst + 18 * stride),
                      _mm256_alignr_epi8(mid_b, b_lo, 13));
  _mm256_storeu_si256((__m256i *)(dst + 19 * stride),
                      _mm256_alignr_epi8(mid_b, b_lo, 12));
  _mm256_storeu_si256((__m256i *)(dst + 20 * stride),
                      _mm256_alignr_epi8(mid_b, b_lo, 11));
  _mm256_storeu_si256((__m256i *)(dst + 21 * stride),
                      _mm256_alignr_epi8(mid_b, b_lo, 10));
  _mm256_storeu_si256((__m256i *)(dst + 22 * stride),
                      _mm256_alignr_epi8(mid_b, b_lo, 9));
  _mm256_storeu_si256((__m256i *)(dst + 23 * stride),
                      _mm256_alignr_epi8(mid_b, b_lo, 8));
  _mm256_storeu_si256((__m256i *)(dst + 24 * stride),
                      _mm256_alignr_epi8(mid_b, b_lo, 7));
  _mm256_storeu_si256((__m256i *)(dst + 25 * stride),
                      _mm256_alignr_epi8(mid_b, b_lo, 6));
  _mm256_storeu_si256((__m256i *)(dst + 26 * stride),
                      _mm256_alignr_epi8(mid_b, b_lo, 5));
  _mm256_storeu_si256((__m256i *)(dst + 27 * stride),
                      _mm256_alignr_epi8(mid_b, b_lo, 4));
  _mm256_storeu_si256((__m256i *)(dst + 28 * stride),
                      _mm256_alignr_epi8(mid_b, b_lo, 3));
  _mm256_storeu_si256((__m256i *)(dst + 29 * stride),
                      _mm256_alignr_epi8(mid_b, b_lo, 2));
  _mm256_storeu_si256((__m256i *)(dst + 30 * stride),
                      _mm256_alignr_epi8(mid_b, b_lo, 1));
  _mm256_storeu_si256((__m256i *)(dst + 31 * stride), b_lo);
}

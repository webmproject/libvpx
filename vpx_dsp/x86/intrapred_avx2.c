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

/*
 *  Copyright (c) 2026 The WebM project authors. All Rights Reserved.
 *
 *  Use of this source code is governed by a BSD-style license
 *  that can be found in the LICENSE file in the root of the source
 *  tree. An additional intellectual property rights grant can be found
 *  in the file PATENTS.  All contributing project authors may
 *  be found in the AUTHORS file in the root of the source tree.
 */

#include <tmmintrin.h>  // SSSE3

#include "./vpx_config.h"
#include "./vpx_dsp_rtcd.h"
#include "vpx/vpx_integer.h"
#include "vpx_dsp/x86/mem_sse2.h"

// Returns (a + 2 * b + c + 2) >> 2 for each byte, bit-exact with AVG3().
static INLINE __m128i avg3_epu8(const __m128i a, const __m128i b,
                                const __m128i c) {
  const __m128i one = _mm_set1_epi8(1);
  const __m128i ac = _mm_subs_epu8(_mm_avg_epu8(a, c),
                                   _mm_and_si128(_mm_xor_si128(a, c), one));
  return _mm_avg_epu8(ac, b);
}

static INLINE __m128i reverse_epu8(const __m128i v) {
  const __m128i reverse_mask =
      _mm_setr_epi8(15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0);
  return _mm_shuffle_epi8(v, reverse_mask);
}

// The d135 border (also used by d117) is the 3-tap filtered edge running from
// the bottom-left to the top-right corner of the block:
//   e = { left[bs - 1], ..., left[0], above[-1], above[0], ..., above[bs - 1] }
//   border[j] = AVG3(e[j], e[j + 1], e[j + 2]), j = 0 .. 2 * bs - 2.
// Hence border[bs - 2 - i] is the AVG3 centered on left[i] (left[-1] being
// above[-1]) and border[bs - 1 + c] is the AVG3 centered on above[c - 1].
// Only left[0, bs) and above[-1, bs) are read.

// 4x4 and 8x8 d135 border: one register, border[0, 2 * bs - 1).
static INLINE __m128i d135_border_4x4(const uint8_t *above,
                                      const uint8_t *left) {
  const __m128i l = _mm_cvtsi32_si128(loadu_int32(left));
  // Pack above[-1..2] and above[0..3] so only exact 5 bytes above[-1..3] read.
  const __m128i a =
      _mm_unpacklo_epi32(_mm_cvtsi32_si128(loadu_int32(above - 1)),
                         _mm_cvtsi32_si128(loadu_int32(above)));
  // { l0, l1, l2, l3, 0, 0, 0, 0, a-1, a0, a1, a2, a0, a1, a2, a3 }
  const __m128i la = _mm_unpacklo_epi64(l, a);
  const __m128i e = _mm_shuffle_epi8(
      la,
      _mm_setr_epi8(3, 2, 1, 0, 8, 9, 10, 11, 15, -1, -1, -1, -1, -1, -1, -1));
  return avg3_epu8(e, _mm_srli_si128(e, 1), _mm_srli_si128(e, 2));
}

static INLINE __m128i d135_border_8x8(const uint8_t *above,
                                      const uint8_t *left) {
  const __m128i left_rev = _mm_shuffle_epi8(
      _mm_loadl_epi64((const __m128i *)left),
      _mm_setr_epi8(7, 6, 5, 4, 3, 2, 1, 0, -1, -1, -1, -1, -1, -1, -1, -1));
  const __m128i above_m1 = _mm_loadl_epi64((const __m128i *)(above - 1));
  const __m128i above_0 = _mm_loadl_epi64((const __m128i *)above);
  const __m128i e_lo = _mm_unpacklo_epi64(left_rev, above_m1);
  // Byte 0 of e_hi holds above[7], keeping reads strictly within above[-1..7].
  const __m128i e_hi = _mm_srli_si128(above_0, 7);
  return avg3_epu8(e_lo, _mm_alignr_epi8(e_hi, e_lo, 1),
                   _mm_alignr_epi8(e_hi, e_lo, 2));
}

// border[0] = border[0, 16), border[1] = border[16, 31). The last byte of
// border[1] is undefined.
static INLINE void d135_border_16x16(const uint8_t *above, const uint8_t *left,
                                     __m128i *border) {
  const __m128i left_rev = reverse_epu8(_mm_loadu_si128((const __m128i *)left));
  const __m128i above_m1 = _mm_loadu_si128((const __m128i *)(above - 1));
  const __m128i above_0 = _mm_loadu_si128((const __m128i *)above);
  border[0] = avg3_epu8(left_rev, _mm_alignr_epi8(above_m1, left_rev, 1),
                        _mm_alignr_epi8(above_m1, left_rev, 2));
  border[1] = avg3_epu8(above_m1, above_0, _mm_srli_si128(above_0, 1));
}

// border[i] = border[16 * i, 16 * i + 16), i = 0 .. 3. The last byte of
// border[3] is undefined.
static INLINE void d135_border_32x32(const uint8_t *above, const uint8_t *left,
                                     __m128i *border) {
  const __m128i left_rev_hi =
      reverse_epu8(_mm_loadu_si128((const __m128i *)(left + 16)));
  const __m128i left_rev_lo =
      reverse_epu8(_mm_loadu_si128((const __m128i *)left));
  const __m128i above_m1 = _mm_loadu_si128((const __m128i *)(above - 1));
  const __m128i above_0 = _mm_loadu_si128((const __m128i *)above);
  const __m128i above_1 = _mm_loadu_si128((const __m128i *)(above + 1));
  const __m128i above_15 = _mm_loadu_si128((const __m128i *)(above + 15));
  const __m128i above_16 = _mm_loadu_si128((const __m128i *)(above + 16));
  border[0] =
      avg3_epu8(left_rev_hi, _mm_alignr_epi8(left_rev_lo, left_rev_hi, 1),
                _mm_alignr_epi8(left_rev_lo, left_rev_hi, 2));
  border[1] = avg3_epu8(left_rev_lo, _mm_alignr_epi8(above_m1, left_rev_lo, 1),
                        _mm_alignr_epi8(above_m1, left_rev_lo, 2));
  border[2] = avg3_epu8(above_m1, above_0, above_1);
  border[3] = avg3_epu8(above_15, above_16, _mm_srli_si128(above_16, 1));
}

// d117 rows r >= 2 are formed by prepending, to row (r & 1), the AVG3 values
// centered on left[r - 3], left[r - 5], ..., left[(r & 1) ^ 1]. These are
// gathered from the d135 border in reverse order so that byte 16 - j holds
// the value prepended at step j:
//   odd[16 - j]  = AVG3 centered on left[2 * j - 1] = border[bs - 1 - 2 * j]
//   even[16 - j] = AVG3 centered on left[2 * j - 2] = border[bs - 2 * j]
// Bytes that are never used are zeroed.
static INLINE void d117_gather_16x16(const __m128i border_lo, __m128i *odd,
                                     __m128i *even) {
  const __m128i odd_mask =
      _mm_setr_epi8(-1, -1, -1, -1, -1, -1, -1, -1, -1, 1, 3, 5, 7, 9, 11, 13);
  const __m128i even_mask =
      _mm_setr_epi8(-1, -1, -1, -1, -1, -1, -1, -1, -1, 2, 4, 6, 8, 10, 12, 14);
  *odd = _mm_shuffle_epi8(border_lo, odd_mask);
  *even = _mm_shuffle_epi8(border_lo, even_mask);
}

static INLINE void d117_gather_32x32(const __m128i *border, __m128i *odd,
                                     __m128i *even) {
  // odd[b] = border[2 * b - 1], even[b] = border[2 * b] for b = 1 .. 15.
  const __m128i odd_mask_0 =
      _mm_setr_epi8(-1, 1, 3, 5, 7, 9, 11, 13, 15, -1, -1, -1, -1, -1, -1, -1);
  const __m128i odd_mask_1 =
      _mm_setr_epi8(-1, -1, -1, -1, -1, -1, -1, -1, -1, 1, 3, 5, 7, 9, 11, 13);
  const __m128i even_mask_0 =
      _mm_setr_epi8(-1, 2, 4, 6, 8, 10, 12, 14, -1, -1, -1, -1, -1, -1, -1, -1);
  const __m128i even_mask_1 =
      _mm_setr_epi8(-1, -1, -1, -1, -1, -1, -1, -1, 0, 2, 4, 6, 8, 10, 12, 14);
  *odd = _mm_or_si128(_mm_shuffle_epi8(border[0], odd_mask_0),
                      _mm_shuffle_epi8(border[1], odd_mask_1));
  *even = _mm_or_si128(_mm_shuffle_epi8(border[0], even_mask_0),
                       _mm_shuffle_epi8(border[1], even_mask_1));
}

static INLINE void store_rows_4x4(uint8_t *dst, ptrdiff_t stride,
                                  const __m128i rows) {
  storeu_int32(dst + 0 * stride, _mm_cvtsi128_si32(rows));
  storeu_int32(dst + 1 * stride, _mm_cvtsi128_si32(_mm_srli_si128(rows, 4)));
  storeu_int32(dst + 2 * stride, _mm_cvtsi128_si32(_mm_srli_si128(rows, 8)));
  storeu_int32(dst + 3 * stride, _mm_cvtsi128_si32(_mm_srli_si128(rows, 12)));
}

// -----------------------------------------------------------------------------
// D135

void vpx_d135_predictor_4x4_ssse3(uint8_t *dst, ptrdiff_t stride,
                                  const uint8_t *above, const uint8_t *left) {
  const __m128i border = d135_border_4x4(above, left);
  // Row r is border[3 - r, 7 - r).
  const __m128i rows = _mm_shuffle_epi8(
      border, _mm_setr_epi8(3, 4, 5, 6, 2, 3, 4, 5, 1, 2, 3, 4, 0, 1, 2, 3));
  store_rows_4x4(dst, stride, rows);
}

void vpx_d135_predictor_8x8_ssse3(uint8_t *dst, ptrdiff_t stride,
                                  const uint8_t *above, const uint8_t *left) {
  const __m128i border = d135_border_8x8(above, left);
  // Row r is border[7 - r, 15 - r).
  _mm_storel_epi64((__m128i *)(dst + 0 * stride), _mm_srli_si128(border, 7));
  _mm_storel_epi64((__m128i *)(dst + 1 * stride), _mm_srli_si128(border, 6));
  _mm_storel_epi64((__m128i *)(dst + 2 * stride), _mm_srli_si128(border, 5));
  _mm_storel_epi64((__m128i *)(dst + 3 * stride), _mm_srli_si128(border, 4));
  _mm_storel_epi64((__m128i *)(dst + 4 * stride), _mm_srli_si128(border, 3));
  _mm_storel_epi64((__m128i *)(dst + 5 * stride), _mm_srli_si128(border, 2));
  _mm_storel_epi64((__m128i *)(dst + 6 * stride), _mm_srli_si128(border, 1));
  _mm_storel_epi64((__m128i *)(dst + 7 * stride), border);
}

// Row r of a 16x16 block is border[15 - r, 31 - r).
#define D135_STORE_ROW_16(r)                        \
  _mm_storeu_si128((__m128i *)(dst + (r) * stride), \
                   _mm_alignr_epi8(border[1], border[0], 15 - (r)))

void vpx_d135_predictor_16x16_ssse3(uint8_t *dst, ptrdiff_t stride,
                                    const uint8_t *above, const uint8_t *left) {
  __m128i border[2];
  d135_border_16x16(above, left, border);
  D135_STORE_ROW_16(0);
  D135_STORE_ROW_16(1);
  D135_STORE_ROW_16(2);
  D135_STORE_ROW_16(3);
  D135_STORE_ROW_16(4);
  D135_STORE_ROW_16(5);
  D135_STORE_ROW_16(6);
  D135_STORE_ROW_16(7);
  D135_STORE_ROW_16(8);
  D135_STORE_ROW_16(9);
  D135_STORE_ROW_16(10);
  D135_STORE_ROW_16(11);
  D135_STORE_ROW_16(12);
  D135_STORE_ROW_16(13);
  D135_STORE_ROW_16(14);
  D135_STORE_ROW_16(15);
}

#undef D135_STORE_ROW_16

// Row r of a 32x32 block is border[31 - r, 63 - r). For r < 16 it starts in
// border[1], otherwise in border[0].
#define D135_STORE_ROW_32(r, i)                                              \
  do {                                                                       \
    _mm_storeu_si128(                                                        \
        (__m128i *)(dst + (r) * stride),                                     \
        _mm_alignr_epi8(border[(i) + 1], border[i], (31 - (r)) & 15));       \
    _mm_storeu_si128(                                                        \
        (__m128i *)(dst + (r) * stride + 16),                                \
        _mm_alignr_epi8(border[(i) + 2], border[(i) + 1], (31 - (r)) & 15)); \
  } while (0)

void vpx_d135_predictor_32x32_ssse3(uint8_t *dst, ptrdiff_t stride,
                                    const uint8_t *above, const uint8_t *left) {
  __m128i border[4];
  d135_border_32x32(above, left, border);
  D135_STORE_ROW_32(0, 1);
  D135_STORE_ROW_32(1, 1);
  D135_STORE_ROW_32(2, 1);
  D135_STORE_ROW_32(3, 1);
  D135_STORE_ROW_32(4, 1);
  D135_STORE_ROW_32(5, 1);
  D135_STORE_ROW_32(6, 1);
  D135_STORE_ROW_32(7, 1);
  D135_STORE_ROW_32(8, 1);
  D135_STORE_ROW_32(9, 1);
  D135_STORE_ROW_32(10, 1);
  D135_STORE_ROW_32(11, 1);
  D135_STORE_ROW_32(12, 1);
  D135_STORE_ROW_32(13, 1);
  D135_STORE_ROW_32(14, 1);
  D135_STORE_ROW_32(15, 1);
  D135_STORE_ROW_32(16, 0);
  D135_STORE_ROW_32(17, 0);
  D135_STORE_ROW_32(18, 0);
  D135_STORE_ROW_32(19, 0);
  D135_STORE_ROW_32(20, 0);
  D135_STORE_ROW_32(21, 0);
  D135_STORE_ROW_32(22, 0);
  D135_STORE_ROW_32(23, 0);
  D135_STORE_ROW_32(24, 0);
  D135_STORE_ROW_32(25, 0);
  D135_STORE_ROW_32(26, 0);
  D135_STORE_ROW_32(27, 0);
  D135_STORE_ROW_32(28, 0);
  D135_STORE_ROW_32(29, 0);
  D135_STORE_ROW_32(30, 0);
  D135_STORE_ROW_32(31, 0);
}

#undef D135_STORE_ROW_32

// -----------------------------------------------------------------------------
// D117

void vpx_d117_predictor_4x4_ssse3(uint8_t *dst, ptrdiff_t stride,
                                  const uint8_t *above, const uint8_t *left) {
  const __m128i border = d135_border_4x4(above, left);
  const __m128i a_lo = _mm_cvtsi32_si128(loadu_int32(above - 1));
  const __m128i a_hi = _mm_cvtsi32_si128(loadu_int32(above));
  const __m128i row0 = _mm_avg_epu8(a_lo, a_hi);
  // { border[0, 8), row0[0, 8) }
  const __m128i src = _mm_unpacklo_epi64(border, row0);
  // row0 = row0[0, 4), row1 = border[3, 7),
  // row2 = { border[2], row0[0, 3) }, row3 = { border[1], border[3, 6) }.
  const __m128i rows = _mm_shuffle_epi8(
      src, _mm_setr_epi8(8, 9, 10, 11, 3, 4, 5, 6, 2, 8, 9, 10, 1, 3, 4, 5));
  store_rows_4x4(dst, stride, rows);
}

void vpx_d117_predictor_8x8_ssse3(uint8_t *dst, ptrdiff_t stride,
                                  const uint8_t *above, const uint8_t *left) {
  const __m128i border = d135_border_8x8(above, left);
  const __m128i above_m1 = _mm_loadl_epi64((const __m128i *)(above - 1));
  const __m128i above_0 = _mm_loadl_epi64((const __m128i *)above);
  const __m128i row0 = _mm_avg_epu8(above_m1, above_0);
  // odd = { 0, 0, 0, 0, 0, border[1], border[3], border[5], row1[0, 8) }
  // with row1 = border[7, 15).
  const __m128i odd = _mm_shuffle_epi8(
      border,
      _mm_setr_epi8(-1, -1, -1, -1, -1, 1, 3, 5, 7, 8, 9, 10, 11, 12, 13, 14));
  // even = { 0, 0, 0, 0, 0, border[2], border[4], border[6], row0[0, 8) }
  const __m128i even = _mm_unpacklo_epi64(
      _mm_shuffle_epi8(border, _mm_setr_epi8(-1, -1, -1, -1, -1, 2, 4, 6, -1,
                                             -1, -1, -1, -1, -1, -1, -1)),
      row0);
  // Rows 2 * k and 2 * k + 1 start at byte 8 - k of even and odd.
  _mm_storel_epi64((__m128i *)(dst + 0 * stride), row0);
  _mm_storel_epi64((__m128i *)(dst + 1 * stride), _mm_srli_si128(odd, 8));
  _mm_storel_epi64((__m128i *)(dst + 2 * stride), _mm_srli_si128(even, 7));
  _mm_storel_epi64((__m128i *)(dst + 3 * stride), _mm_srli_si128(odd, 7));
  _mm_storel_epi64((__m128i *)(dst + 4 * stride), _mm_srli_si128(even, 6));
  _mm_storel_epi64((__m128i *)(dst + 5 * stride), _mm_srli_si128(odd, 6));
  _mm_storel_epi64((__m128i *)(dst + 6 * stride), _mm_srli_si128(even, 5));
  _mm_storel_epi64((__m128i *)(dst + 7 * stride), _mm_srli_si128(odd, 5));
}

// Rows 2 * k and 2 * k + 1 of a 16x16 block.
#define D117_STORE_ROWS_16(k)                                   \
  do {                                                          \
    _mm_storeu_si128((__m128i *)(dst + (2 * (k)) * stride),     \
                     _mm_alignr_epi8(row0, even, 16 - (k)));    \
    _mm_storeu_si128((__m128i *)(dst + (2 * (k) + 1) * stride), \
                     _mm_alignr_epi8(row1, odd, 16 - (k)));     \
  } while (0)

void vpx_d117_predictor_16x16_ssse3(uint8_t *dst, ptrdiff_t stride,
                                    const uint8_t *above, const uint8_t *left) {
  __m128i border[2], odd, even;
  const __m128i row0 =
      _mm_avg_epu8(_mm_loadu_si128((const __m128i *)(above - 1)),
                   _mm_loadu_si128((const __m128i *)above));
  __m128i row1;
  d135_border_16x16(above, left, border);
  row1 = _mm_alignr_epi8(border[1], border[0], 15);
  d117_gather_16x16(border[0], &odd, &even);
  _mm_storeu_si128((__m128i *)dst, row0);
  _mm_storeu_si128((__m128i *)(dst + stride), row1);
  D117_STORE_ROWS_16(1);
  D117_STORE_ROWS_16(2);
  D117_STORE_ROWS_16(3);
  D117_STORE_ROWS_16(4);
  D117_STORE_ROWS_16(5);
  D117_STORE_ROWS_16(6);
  D117_STORE_ROWS_16(7);
}

#undef D117_STORE_ROWS_16

// Rows 2 * k and 2 * k + 1 of a 32x32 block.
#define D117_STORE_ROWS_32(k)                                      \
  do {                                                             \
    uint8_t *const row_even = dst + (2 * (k)) * stride;            \
    uint8_t *const row_odd = row_even + stride;                    \
    _mm_storeu_si128((__m128i *)row_even,                          \
                     _mm_alignr_epi8(row0[0], even, 16 - (k)));    \
    _mm_storeu_si128((__m128i *)(row_even + 16),                   \
                     _mm_alignr_epi8(row0[1], row0[0], 16 - (k))); \
    _mm_storeu_si128((__m128i *)row_odd,                           \
                     _mm_alignr_epi8(row1[0], odd, 16 - (k)));     \
    _mm_storeu_si128((__m128i *)(row_odd + 16),                    \
                     _mm_alignr_epi8(row1[1], row1[0], 16 - (k))); \
  } while (0)

void vpx_d117_predictor_32x32_ssse3(uint8_t *dst, ptrdiff_t stride,
                                    const uint8_t *above, const uint8_t *left) {
  __m128i border[4], row0[2], row1[2], odd, even;
  row0[0] = _mm_avg_epu8(_mm_loadu_si128((const __m128i *)(above - 1)),
                         _mm_loadu_si128((const __m128i *)above));
  row0[1] = _mm_avg_epu8(_mm_loadu_si128((const __m128i *)(above + 15)),
                         _mm_loadu_si128((const __m128i *)(above + 16)));
  d135_border_32x32(above, left, border);
  row1[0] = _mm_alignr_epi8(border[2], border[1], 15);
  row1[1] = _mm_alignr_epi8(border[3], border[2], 15);
  d117_gather_32x32(border, &odd, &even);
  _mm_storeu_si128((__m128i *)dst, row0[0]);
  _mm_storeu_si128((__m128i *)(dst + 16), row0[1]);
  _mm_storeu_si128((__m128i *)(dst + stride), row1[0]);
  _mm_storeu_si128((__m128i *)(dst + stride + 16), row1[1]);
  D117_STORE_ROWS_32(1);
  D117_STORE_ROWS_32(2);
  D117_STORE_ROWS_32(3);
  D117_STORE_ROWS_32(4);
  D117_STORE_ROWS_32(5);
  D117_STORE_ROWS_32(6);
  D117_STORE_ROWS_32(7);
  D117_STORE_ROWS_32(8);
  D117_STORE_ROWS_32(9);
  D117_STORE_ROWS_32(10);
  D117_STORE_ROWS_32(11);
  D117_STORE_ROWS_32(12);
  D117_STORE_ROWS_32(13);
  D117_STORE_ROWS_32(14);
  D117_STORE_ROWS_32(15);
}

#undef D117_STORE_ROWS_32

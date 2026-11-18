/*
 *  Copyright (c) 2026 The WebM project authors. All Rights Reserved.
 *
 *  Use of this source code is governed by a BSD-style license
 *  that can be found in the LICENSE file in the root of the source
 *  tree. An additional intellectual property rights grant can be found
 *  in the file PATENTS.  All contributing project authors may
 *  be found in the AUTHORS file in the root of the source tree.
 */

#include <assert.h>
#include <immintrin.h>  // AVX2

#include "./vp9_rtcd.h"
#include "./vpx_config.h"
#include "./vpx_scale_rtcd.h"
#include "vp9/common/vp9_filter.h"
#include "vpx/vpx_integer.h"
#include "vpx_dsp/x86/convolve_avx2.h"
#include "vpx_scale/yv12config.h"

// AVX2 versions of the 2:1 and 4:1 down-scalers. All other ratios are
// forwarded to the SSSE3 implementation. Every kernel produces bit-exact
// results with vp9_scale_and_extend_frame_ssse3() (and therefore with the C
// reference): the arithmetic of each output pixel mirrors the SSSE3 code,
// only the number of pixels processed per instruction differs.
//
// Width handling: each row is processed up to (dst_w + 15) & ~15 output
// pixels. 32 pixels are produced per iteration while at least 32 remain, and a
// final 16-pixel step handles the remainder. For the 8-tap general kernels,
// SSSE3 rounds width to 4/8 (2:1) or 2/8 (4:1) and height to 4/2, whereas this
// AVX2 path rounds width to 16 (matching SSSE3 phase_0/bilinear, reading up to
// src + 2 * max_width + 2 or src + 4 * max_width, still within
// VP9_ENC_BORDER_IN_PIXELS) and writes exact dst_h rows.

// Reorders the 64-bit quarters produced by _mm256_packus_epi16() of two
// in-order 16-lane vectors back into linear order.
static VPX_FORCE_INLINE __m256i unpermute_pack16_avx2(const __m256i *v) {
  return _mm256_permute4x64_epi64(*v, 0xD8);
}

// Reorders the 32-bit groups produced by two levels of 256-bit packing of four
// in-order 8-lane vectors back into linear order.
static VPX_FORCE_INLINE __m256i unpermute_pack32_avx2(const __m256i *v) {
  return _mm256_permutevar8x32_epi32(*v,
                                     _mm256_setr_epi32(0, 4, 1, 5, 2, 6, 3, 7));
}

// -----------------------------------------------------------------------------
// Phase 0 decimation.

static void scale_plane_2_to_1_phase_0_avx2(const uint8_t *src,
                                            const ptrdiff_t src_stride,
                                            uint8_t *dst,
                                            const ptrdiff_t dst_stride,
                                            const int dst_w, const int dst_h) {
  const int max_width = (dst_w + 15) & ~15;
  const __m256i mask = _mm256_set1_epi16(0x00FF);
  int y = dst_h;
  assert(dst_w > 0 && dst_h > 0);

  do {
    int x = 0;
    for (; x + 32 <= max_width; x += 32) {
      const __m256i a = _mm256_loadu_si256((const __m256i *)(src + 2 * x));
      const __m256i b = _mm256_loadu_si256((const __m256i *)(src + 2 * x + 32));
      const __m256i d = _mm256_packus_epi16(_mm256_and_si256(a, mask),
                                            _mm256_and_si256(b, mask));
      _mm256_storeu_si256((__m256i *)(dst + x), unpermute_pack16_avx2(&d));
    }
    if (x < max_width) {
      const __m128i m = _mm256_castsi256_si128(mask);
      const __m128i a = _mm_loadu_si128((const __m128i *)(src + 2 * x));
      const __m128i b = _mm_loadu_si128((const __m128i *)(src + 2 * x + 16));
      _mm_storeu_si128(
          (__m128i *)(dst + x),
          _mm_packus_epi16(_mm_and_si128(a, m), _mm_and_si128(b, m)));
    }
    src += 2 * src_stride;
    dst += dst_stride;
  } while (--y);
}

static void scale_plane_4_to_1_phase_0_avx2(const uint8_t *src,
                                            const ptrdiff_t src_stride,
                                            uint8_t *dst,
                                            const ptrdiff_t dst_stride,
                                            const int dst_w, const int dst_h) {
  const int max_width = (dst_w + 15) & ~15;
  const __m256i mask = _mm256_set1_epi32(0x000000FF);
  int y = dst_h;
  assert(dst_w > 0 && dst_h > 0);

  do {
    int x = 0;
    for (; x + 32 <= max_width; x += 32) {
      const uint8_t *const s = src + 4 * x;
      const __m256i a = _mm256_and_si256(
          _mm256_loadu_si256((const __m256i *)(s + 0 * 32)), mask);
      const __m256i b = _mm256_and_si256(
          _mm256_loadu_si256((const __m256i *)(s + 1 * 32)), mask);
      const __m256i c = _mm256_and_si256(
          _mm256_loadu_si256((const __m256i *)(s + 2 * 32)), mask);
      const __m256i d = _mm256_and_si256(
          _mm256_loadu_si256((const __m256i *)(s + 3 * 32)), mask);
      const __m256i ab = _mm256_packus_epi32(a, b);
      const __m256i cd = _mm256_packus_epi32(c, d);
      const __m256i abcd = _mm256_packus_epi16(ab, cd);
      _mm256_storeu_si256((__m256i *)(dst + x), unpermute_pack32_avx2(&abcd));
    }
    if (x < max_width) {
      const uint8_t *const s = src + 4 * x;
      const __m128i m = _mm256_castsi256_si128(mask);
      const __m128i a =
          _mm_and_si128(_mm_loadu_si128((const __m128i *)(s + 0 * 16)), m);
      const __m128i b =
          _mm_and_si128(_mm_loadu_si128((const __m128i *)(s + 1 * 16)), m);
      const __m128i c =
          _mm_and_si128(_mm_loadu_si128((const __m128i *)(s + 2 * 16)), m);
      const __m128i d =
          _mm_and_si128(_mm_loadu_si128((const __m128i *)(s + 3 * 16)), m);
      const __m128i ab = _mm_packus_epi16(a, b);
      const __m128i cd = _mm_packus_epi16(c, d);
      _mm_storeu_si128((__m128i *)(dst + x), _mm_packus_epi16(ab, cd));
    }
    src += 4 * src_stride;
    dst += dst_stride;
  } while (--y);
}

// -----------------------------------------------------------------------------
// Bilinear (2 taps at kernel positions 3 and 4). c0c1 holds (c0, c1) as
// adjacent unsigned/signed bytes; both are non-negative and c0 + c1 == 128, so
// the 16-bit intermediate never saturates.

static VPX_FORCE_INLINE __m256i bilinear_round_avx2(const __m256i *t) {
  return _mm256_srai_epi16(_mm256_adds_epi16(*t, _mm256_set1_epi16(1 << 6)), 7);
}

static VPX_FORCE_INLINE __m256i bilinear_kernel_avx2(const __m256i *s0,
                                                     const __m256i *s1,
                                                     const __m256i *c0c1) {
  const __m256i m0 = _mm256_maddubs_epi16(*s0, *c0c1);
  const __m256i m1 = _mm256_maddubs_epi16(*s1, *c0c1);
  const __m256i t0 = bilinear_round_avx2(&m0);
  const __m256i t1 = bilinear_round_avx2(&m1);
  return _mm256_packus_epi16(t0, t1);
}

static VPX_FORCE_INLINE __m128i bilinear_kernel_sse(const __m128i *s0,
                                                    const __m128i *s1,
                                                    const __m128i *c0c1) {
  const __m128i k_64 = _mm_set1_epi16(1 << 6);
  const __m128i t0 =
      _mm_srai_epi16(_mm_adds_epi16(_mm_maddubs_epi16(*s0, *c0c1), k_64), 7);
  const __m128i t1 =
      _mm_srai_epi16(_mm_adds_epi16(_mm_maddubs_epi16(*s1, *c0c1), k_64), 7);
  return _mm_packus_epi16(t0, t1);
}

// Vertical bilinear step: element-wise, so it preserves any lane permutation
// of its inputs.
static VPX_FORCE_INLINE __m256i bilinear_vert_avx2(const __m256i *r0,
                                                   const __m256i *r1,
                                                   const __m256i *c0c1) {
  const __m256i lo = _mm256_unpacklo_epi8(*r0, *r1);
  const __m256i hi = _mm256_unpackhi_epi8(*r0, *r1);
  return bilinear_kernel_avx2(&lo, &hi, c0c1);
}

static void scale_plane_2_to_1_bilinear_avx2(const uint8_t *src,
                                             const ptrdiff_t src_stride,
                                             uint8_t *dst,
                                             const ptrdiff_t dst_stride,
                                             const int dst_w, const int dst_h,
                                             const __m256i *const c0c1_ptr) {
  const int max_width = (dst_w + 15) & ~15;
  const __m256i c0c1 = *c0c1_ptr;
  const __m128i c0c1_128 = _mm256_castsi256_si128(c0c1);
  int y = dst_h;
  assert(dst_w > 0 && dst_h > 0);

  do {
    int x = 0;
    for (; x + 32 <= max_width; x += 32) {
      const uint8_t *const s = src + 2 * x;
      const __m256i s00 = _mm256_loadu_si256((const __m256i *)(s + 0));
      const __m256i s01 = _mm256_loadu_si256((const __m256i *)(s + 32));
      const __m256i s10 =
          _mm256_loadu_si256((const __m256i *)(s + src_stride + 0));
      const __m256i s11 =
          _mm256_loadu_si256((const __m256i *)(s + src_stride + 32));
      // Horizontal. Output lanes: [0-7 16-23 | 8-15 24-31].
      const __m256i h0 = bilinear_kernel_avx2(&s00, &s01, &c0c1);
      const __m256i h1 = bilinear_kernel_avx2(&s10, &s11, &c0c1);
      // Vertical.
      const __m256i d = bilinear_vert_avx2(&h0, &h1, &c0c1);
      _mm256_storeu_si256((__m256i *)(dst + x), unpermute_pack16_avx2(&d));
    }
    if (x < max_width) {
      const uint8_t *const s = src + 2 * x;
      const __m128i s00 = _mm_loadu_si128((const __m128i *)(s + 0));
      const __m128i s01 = _mm_loadu_si128((const __m128i *)(s + 16));
      const __m128i s10 =
          _mm_loadu_si128((const __m128i *)(s + src_stride + 0));
      const __m128i s11 =
          _mm_loadu_si128((const __m128i *)(s + src_stride + 16));
      const __m128i h0 = bilinear_kernel_sse(&s00, &s01, &c0c1_128);
      const __m128i h1 = bilinear_kernel_sse(&s10, &s11, &c0c1_128);
      const __m128i v0 = _mm_unpacklo_epi8(h0, h1);
      const __m128i v1 = _mm_unpackhi_epi8(h0, h1);
      const __m128i d = bilinear_kernel_sse(&v0, &v1, &c0c1_128);
      _mm_storeu_si128((__m128i *)(dst + x), d);
    }
    src += 2 * src_stride;
    dst += dst_stride;
  } while (--y);
}

// Horizontal 4:1 bilinear step for 8 output pixels: uses source bytes 4x and
// 4x + 1 of each 32-bit group. c0c1_32 holds (c0, c1, 0, 0) per 32-bit group,
// so every group yields one non-negative 32-bit sum.
static VPX_FORCE_INLINE __m256i
bilinear_4_to_1_hsum_avx2(const uint8_t *const s, const __m256i *c0c1_32) {
  return _mm256_maddubs_epi16(_mm256_loadu_si256((const __m256i *)s), *c0c1_32);
}

static VPX_FORCE_INLINE __m256i bilinear_4_to_1_hround_avx2(const __m256i *a,
                                                            const __m256i *b) {
  const __m256i p = _mm256_packus_epi32(*a, *b);
  return bilinear_round_avx2(&p);
}

static void scale_plane_4_to_1_bilinear_avx2(const uint8_t *src,
                                             const ptrdiff_t src_stride,
                                             uint8_t *dst,
                                             const ptrdiff_t dst_stride,
                                             const int dst_w, const int dst_h,
                                             const __m256i *const c0c1_ptr) {
  const int max_width = (dst_w + 15) & ~15;
  const __m256i c0c1 = *c0c1_ptr;
  const __m256i c0c1_32 = _mm256_and_si256(c0c1, _mm256_set1_epi32(0xFFFF));
  int y = dst_h;
  assert(dst_w > 0 && dst_h > 0);

  do {
    int x = 0;
    for (; x + 32 <= max_width; x += 32) {
      const uint8_t *const s0 = src + 4 * x;
      const uint8_t *const s1 = s0 + src_stride;
      const __m256i s00 = bilinear_4_to_1_hsum_avx2(s0, &c0c1_32);
      const __m256i s01 = bilinear_4_to_1_hsum_avx2(s0 + 32, &c0c1_32);
      const __m256i s02 = bilinear_4_to_1_hsum_avx2(s0 + 64, &c0c1_32);
      const __m256i s03 = bilinear_4_to_1_hsum_avx2(s0 + 96, &c0c1_32);
      const __m256i s10 = bilinear_4_to_1_hsum_avx2(s1, &c0c1_32);
      const __m256i s11 = bilinear_4_to_1_hsum_avx2(s1 + 32, &c0c1_32);
      const __m256i s12 = bilinear_4_to_1_hsum_avx2(s1 + 64, &c0c1_32);
      const __m256i s13 = bilinear_4_to_1_hsum_avx2(s1 + 96, &c0c1_32);
      // Horizontal. Output 32-bit groups:
      // [0-3 8-11 16-19 24-27 | 4-7 12-15 20-23 28-31].
      const __m256i h0 =
          _mm256_packus_epi16(bilinear_4_to_1_hround_avx2(&s00, &s01),
                              bilinear_4_to_1_hround_avx2(&s02, &s03));
      const __m256i h1 =
          _mm256_packus_epi16(bilinear_4_to_1_hround_avx2(&s10, &s11),
                              bilinear_4_to_1_hround_avx2(&s12, &s13));
      // Vertical.
      const __m256i d = bilinear_vert_avx2(&h0, &h1, &c0c1);
      _mm256_storeu_si256((__m256i *)(dst + x), unpermute_pack32_avx2(&d));
    }
    if (x < max_width) {
      const uint8_t *const s0 = src + 4 * x;
      const uint8_t *const s1 = s0 + src_stride;
      // Output 32-bit groups: [0-3 8-11 0-3 8-11 | 4-7 12-15 4-7 12-15].
      const __m256i s00 = bilinear_4_to_1_hsum_avx2(s0, &c0c1_32);
      const __m256i s01 = bilinear_4_to_1_hsum_avx2(s0 + 32, &c0c1_32);
      const __m256i s10 = bilinear_4_to_1_hsum_avx2(s1, &c0c1_32);
      const __m256i s11 = bilinear_4_to_1_hsum_avx2(s1 + 32, &c0c1_32);
      const __m256i a = bilinear_4_to_1_hround_avx2(&s00, &s01);
      const __m256i b = bilinear_4_to_1_hround_avx2(&s10, &s11);
      const __m256i h0 = _mm256_packus_epi16(a, a);
      const __m256i h1 = _mm256_packus_epi16(b, b);
      const __m256i v = bilinear_vert_avx2(&h0, &h1, &c0c1);
      const __m256i d = unpermute_pack32_avx2(&v);
      _mm_storeu_si128((__m128i *)(dst + x), _mm256_castsi256_si128(d));
    }
    src += 4 * src_stride;
    dst += dst_stride;
  } while (--y);
}

// -----------------------------------------------------------------------------
// General 8-tap 2:1 and 4:1 scalers. Both are separable two-pass filters with
// an 8-bit rounded intermediate, matching vpx_scaled_2d() / the SSSE3 code.
// Instead of transposing through a temporary buffer, the horizontal pass is
// computed directly on rows (the 2:1 / 4:1 decimation makes the tap pairs line
// up with 16-bit / 32-bit lanes), and the vertical pass slides a window of
// horizontally filtered rows down a 32 (or 16) pixel wide column strip.

// Horizontal 2:1 for 16 output pixels: s points at src[2 * x - 3]. Byte pairs
// (2x-3, 2x-2), (2x-1, 2x), (2x+1, 2x+2), (2x+3, 2x+4) are the 16-bit lanes of
// loads at s, s + 2, s + 4 and s + 6. Returns 16 in-order 16-bit results.
static VPX_FORCE_INLINE __m256i
hfilter_2_to_1_x16_avx2(const uint8_t *const s, const __m256i *const f) {
  __m256i v[4];
  v[0] = _mm256_loadu_si256((const __m256i *)(s + 0));
  v[1] = _mm256_loadu_si256((const __m256i *)(s + 2));
  v[2] = _mm256_loadu_si256((const __m256i *)(s + 4));
  v[3] = _mm256_loadu_si256((const __m256i *)(s + 6));
  return convolve8_16_avx2(v, f);
}

// Horizontally filtered 8-bit row for a strip. For wide strips the 64-bit
// quarters are [0-7 16-23 | 8-15 24-31]; narrow strips duplicate 0-15 as
// [0-7 0-7 | 8-15 8-15].
static VPX_FORCE_INLINE __m256i hfilter_2_to_1_row_avx2(const uint8_t *const s,
                                                        const __m256i *const f,
                                                        const int wide) {
  const __m256i a = hfilter_2_to_1_x16_avx2(s, f);
  const __m256i b = wide ? hfilter_2_to_1_x16_avx2(s + 32, f) : a;
  return _mm256_packus_epi16(a, b);
}

// Interleaves two horizontally filtered rows into lo[i] / hi[i].
static VPX_FORCE_INLINE void interleave_rows_avx2(const __m256i *r0,
                                                  const __m256i *r1,
                                                  __m256i *const lo,
                                                  __m256i *const hi,
                                                  const int i) {
  lo[i] = _mm256_unpacklo_epi8(*r0, *r1);
  hi[i] = _mm256_unpackhi_epi8(*r0, *r1);
}

// Vertical 8-tap from four interleaved row pairs. Element-wise.
static VPX_FORCE_INLINE __m256i vfilter_pairs_avx2(const __m256i *const lo,
                                                   const __m256i *const hi,
                                                   const __m256i *const f) {
  return _mm256_packus_epi16(convolve8_16_avx2(lo, f),
                             convolve8_16_avx2(hi, f));
}

static VPX_FORCE_INLINE void store_strip_avx2(uint8_t *const dst,
                                              const __m256i *v,
                                              const int wide) {
  if (wide) {
    _mm256_storeu_si256((__m256i *)dst, *v);
  } else {
    _mm_storeu_si128((__m128i *)dst, _mm256_castsi256_si128(*v));
  }
}

// One 32 (wide) or 16 pixel wide column strip of the 2:1 general scaler.
// src points at the source pixel co-located with dst[0].
static VPX_FORCE_INLINE void scale_2_to_1_general_strip_avx2(
    const uint8_t *src, const ptrdiff_t src_stride, uint8_t *dst,
    const ptrdiff_t dst_stride, const int h, const __m256i *const f,
    const int wide) {
  // Output row y uses source rows 2y-3 .. 2y+4, i.e. row pairs
  // P(y) .. P(y+3) with P(j) = (2j-3, 2j-2).
  __m256i lo[4], hi[4];
  int i, y;
  src -= 3 * src_stride + 3;
  for (i = 0; i < 3; ++i) {
    const __m256i r0 = hfilter_2_to_1_row_avx2(src, f, wide);
    const __m256i r1 = hfilter_2_to_1_row_avx2(src + src_stride, f, wide);
    interleave_rows_avx2(&r0, &r1, lo, hi, i);
    src += 2 * src_stride;
  }

  for (y = 0; y < h; ++y) {
    const __m256i r0 = hfilter_2_to_1_row_avx2(src, f, wide);
    const __m256i r1 = hfilter_2_to_1_row_avx2(src + src_stride, f, wide);
    interleave_rows_avx2(&r0, &r1, lo, hi, 3);
    src += 2 * src_stride;
    {
      const __m256i vp = vfilter_pairs_avx2(lo, hi, f);
      const __m256i out = unpermute_pack16_avx2(&vp);
      store_strip_avx2(dst, &out, wide);
    }
    dst += dst_stride;
    for (i = 0; i < 3; ++i) {
      lo[i] = lo[i + 1];
      hi[i] = hi[i + 1];
    }
  }
}

static void scale_plane_2_to_1_general_avx2(const uint8_t *src,
                                            const ptrdiff_t src_stride,
                                            uint8_t *dst,
                                            const ptrdiff_t dst_stride,
                                            const int w, const int h,
                                            const int16_t *const coef) {
  const int max_width = (w + 15) & ~15;
  __m256i f[4];
  int x = 0;

  assert(w && h);
  shuffle_filter_avx2(coef, f);

  for (; x + 32 <= max_width; x += 32) {
    scale_2_to_1_general_strip_avx2(src + 2 * x, src_stride, dst + x,
                                    dst_stride, h, f, 1);
  }
  if (x < max_width) {
    scale_2_to_1_general_strip_avx2(src + 2 * x, src_stride, dst + x,
                                    dst_stride, h, f, 0);
  }
}

// Horizontal 4:1 for 8 output pixels: s points at src[4 * x - 3]. The pairs
// (4x-3, 4x-2), (4x-1, 4x) are the two 16-bit halves of each 32-bit lane of the
// load at s, and (4x+1, 4x+2), (4x+3, 4x+4) those of the load at s + 4.
// f0123 / f4567 hold taps (0, 1, 2, 3) / (4, 5, 6, 7) per 32-bit lane.
// Returns 8 in-order 32-bit results in [-256, 255], computed with the same
// 16-bit arithmetic as convolve8_8_ssse3().
static VPX_FORCE_INLINE __m256i hfilter_4_to_1_x8_avx2(const uint8_t *const s,
                                                       const __m256i *f0123,
                                                       const __m256i *f4567) {
  const __m256i k_64_lo = _mm256_set1_epi32(1 << 6);
  const __m256i m0 = _mm256_maddubs_epi16(
      _mm256_loadu_si256((const __m256i *)(s + 0)), *f0123);
  const __m256i m1 = _mm256_maddubs_epi16(
      _mm256_loadu_si256((const __m256i *)(s + 4)), *f4567);
  // 16-bit halves: low = x0 + x2 + 64, high = x1 + x3 (wrapping adds).
  const __m256i t = _mm256_add_epi16(_mm256_add_epi16(m0, m1), k_64_lo);
  // low half = saturate(x0 + x2 + 64 + x1 + x3).
  const __m256i sum = _mm256_adds_epi16(t, _mm256_srli_epi32(t, 16));
  // Sign-extend the low half and shift by 7.
  return _mm256_srai_epi32(_mm256_slli_epi32(sum, 16), 16 + 7);
}

// Horizontally filtered 8-bit row for a strip. For wide strips the 32-bit
// groups are [0-3 8-11 16-19 24-27 | 4-7 12-15 20-23 28-31]; narrow strips use
// [0-3 8-11 0-3 8-11 | 4-7 12-15 4-7 12-15].
static VPX_FORCE_INLINE __m256i hfilter_4_to_1_row_avx2(const uint8_t *const s,
                                                        const __m256i *f0123,
                                                        const __m256i *f4567,
                                                        const int wide) {
  const __m256i a = hfilter_4_to_1_x8_avx2(s + 0, f0123, f4567);
  const __m256i b = hfilter_4_to_1_x8_avx2(s + 32, f0123, f4567);
  const __m256i ab = _mm256_packs_epi32(a, b);
  if (wide) {
    const __m256i c = hfilter_4_to_1_x8_avx2(s + 64, f0123, f4567);
    const __m256i d = hfilter_4_to_1_x8_avx2(s + 96, f0123, f4567);
    return _mm256_packus_epi16(ab, _mm256_packs_epi32(c, d));
  }
  return _mm256_packus_epi16(ab, ab);
}

// One 32 (wide) or 16 pixel wide column strip of the 4:1 general scaler.
// src points at the source pixel co-located with dst[0].
static VPX_FORCE_INLINE void scale_4_to_1_general_strip_avx2(
    const uint8_t *src, const ptrdiff_t src_stride, uint8_t *dst,
    const ptrdiff_t dst_stride, const int h, const __m256i *const f,
    const __m256i *f0123, const __m256i *f4567, const int wide) {
  // Output row y uses source rows 4y-3 .. 4y+4, i.e. row pairs
  // Q(2y) .. Q(2y+3) with Q(j) = (2j-3, 2j-2).
  __m256i lo[4], hi[4];
  int i, y;
  src -= 3 * src_stride + 3;
  for (i = 0; i < 2; ++i) {
    const __m256i r0 = hfilter_4_to_1_row_avx2(src, f0123, f4567, wide);
    const __m256i r1 =
        hfilter_4_to_1_row_avx2(src + src_stride, f0123, f4567, wide);
    interleave_rows_avx2(&r0, &r1, lo, hi, i);
    src += 2 * src_stride;
  }

  for (y = 0; y < h; ++y) {
    for (i = 2; i < 4; ++i) {
      const __m256i r0 = hfilter_4_to_1_row_avx2(src, f0123, f4567, wide);
      const __m256i r1 =
          hfilter_4_to_1_row_avx2(src + src_stride, f0123, f4567, wide);
      interleave_rows_avx2(&r0, &r1, lo, hi, i);
      src += 2 * src_stride;
    }
    {
      const __m256i vp = vfilter_pairs_avx2(lo, hi, f);
      const __m256i out = unpermute_pack32_avx2(&vp);
      store_strip_avx2(dst, &out, wide);
    }
    dst += dst_stride;
    lo[0] = lo[2];
    hi[0] = hi[2];
    lo[1] = lo[3];
    hi[1] = hi[3];
  }
}

static void scale_plane_4_to_1_general_avx2(const uint8_t *src,
                                            const ptrdiff_t src_stride,
                                            uint8_t *dst,
                                            const ptrdiff_t dst_stride,
                                            const int w, const int h,
                                            const int16_t *const coef) {
  const int max_width = (w + 15) & ~15;
  __m256i f[4];
  __m256i f0123, f4567;
  int x = 0;

  assert(w && h);
  shuffle_filter_avx2(coef, f);
  // Taps (0, 1) / (4, 5) in the low and (2, 3) / (6, 7) in the high 16 bits of
  // every 32-bit lane.
  f0123 = _mm256_blend_epi16(f[0], f[1], 0xAA);
  f4567 = _mm256_blend_epi16(f[2], f[3], 0xAA);

  for (; x + 32 <= max_width; x += 32) {
    scale_4_to_1_general_strip_avx2(src + 4 * x, src_stride, dst + x,
                                    dst_stride, h, f, &f0123, &f4567, 1);
  }
  if (x < max_width) {
    scale_4_to_1_general_strip_avx2(src + 4 * x, src_stride, dst + x,
                                    dst_stride, h, f, &f0123, &f4567, 0);
  }
}

// -----------------------------------------------------------------------------

typedef void (*ScalePlanePhase0Fn)(const uint8_t *src, ptrdiff_t src_stride,
                                   uint8_t *dst, ptrdiff_t dst_stride,
                                   int dst_w, int dst_h);
typedef void (*ScalePlaneBilinearFn)(const uint8_t *src, ptrdiff_t src_stride,
                                     uint8_t *dst, ptrdiff_t dst_stride,
                                     int dst_w, int dst_h, const __m256i *c0c1);
typedef void (*ScalePlaneGeneralFn)(const uint8_t *src, ptrdiff_t src_stride,
                                    uint8_t *dst, ptrdiff_t dst_stride, int w,
                                    int h, const int16_t *coef);

void vp9_scale_and_extend_frame_avx2(const YV12_BUFFER_CONFIG *src,
                                     YV12_BUFFER_CONFIG *dst,
                                     INTERP_FILTER filter_type,
                                     int phase_scaler) {
  const int src_w = src->y_crop_width;
  const int src_h = src->y_crop_height;
  const int dst_w = dst->y_crop_width;
  const int dst_h = dst->y_crop_height;
  const int dst_uv_w = dst->uv_crop_width;
  const int dst_uv_h = dst->uv_crop_height;
  ScalePlanePhase0Fn phase_0_fn;
  ScalePlaneBilinearFn bilinear_fn;
  ScalePlaneGeneralFn general_fn;

  // phase_scaler is usually 0 or 8.
  assert(phase_scaler >= 0 && phase_scaler < 16);

  if (src->subsampling_x != dst->subsampling_x ||
      src->subsampling_y != dst->subsampling_y) {
    vp9_scale_and_extend_frame_c(src, dst, filter_type, phase_scaler);
    return;
  }

  if (dst_w * 2 == src_w && dst_h * 2 == src_h) {
    phase_0_fn = scale_plane_2_to_1_phase_0_avx2;
    bilinear_fn = scale_plane_2_to_1_bilinear_avx2;
    general_fn = scale_plane_2_to_1_general_avx2;
  } else if (4 * dst_w == src_w && 4 * dst_h == src_h) {
    phase_0_fn = scale_plane_4_to_1_phase_0_avx2;
    bilinear_fn = scale_plane_4_to_1_bilinear_avx2;
    general_fn = scale_plane_4_to_1_general_avx2;
  } else {
    // 4:3, 1:2 and all other ratios.
#if HAVE_SSSE3
    vp9_scale_and_extend_frame_ssse3(src, dst, filter_type, phase_scaler);
#else
    vp9_scale_and_extend_frame_c(src, dst, filter_type, phase_scaler);
#endif
    return;
  }

  if (phase_scaler == 0) {
    phase_0_fn(src->y_buffer, src->y_stride, dst->y_buffer, dst->y_stride,
               dst_w, dst_h);
    phase_0_fn(src->u_buffer, src->uv_stride, dst->u_buffer, dst->uv_stride,
               dst_uv_w, dst_uv_h);
    phase_0_fn(src->v_buffer, src->uv_stride, dst->v_buffer, dst->uv_stride,
               dst_uv_w, dst_uv_h);
  } else if (filter_type == BILINEAR) {
    const int16_t c0 = vp9_filter_kernels[BILINEAR][phase_scaler][3];
    const int16_t c1 = vp9_filter_kernels[BILINEAR][phase_scaler][4];
    const __m256i c0c1 =
        _mm256_set1_epi16((int16_t)(c0 | (c1 << 8)));  // c0 and c1 >= 0
    bilinear_fn(src->y_buffer, src->y_stride, dst->y_buffer, dst->y_stride,
                dst_w, dst_h, &c0c1);
    bilinear_fn(src->u_buffer, src->uv_stride, dst->u_buffer, dst->uv_stride,
                dst_uv_w, dst_uv_h, &c0c1);
    bilinear_fn(src->v_buffer, src->uv_stride, dst->v_buffer, dst->uv_stride,
                dst_uv_w, dst_uv_h, &c0c1);
  } else {
    const int16_t *const coef = vp9_filter_kernels[filter_type][phase_scaler];
    general_fn(src->y_buffer, src->y_stride, dst->y_buffer, dst->y_stride,
               dst_w, dst_h, coef);
    general_fn(src->u_buffer, src->uv_stride, dst->u_buffer, dst->uv_stride,
               dst_uv_w, dst_uv_h, coef);
    general_fn(src->v_buffer, src->uv_stride, dst->v_buffer, dst->uv_stride,
               dst_uv_w, dst_uv_h, coef);
  }

  vpx_extend_frame_borders(dst);
}

/*
 *  Copyright (c) 2012 The WebM project authors. All Rights Reserved.
 *
 *  Use of this source code is governed by a BSD-style license
 *  that can be found in the LICENSE file in the root of the source
 *  tree. An additional intellectual property rights grant can be found
 *  in the file PATENTS.  All contributing project authors may
 *  be found in the AUTHORS file in the root of the source tree.
 */

#include <assert.h>
#include <immintrin.h>  // AVX2
#include <stddef.h>
#include "./vpx_config.h"
#include "./vpx_dsp_rtcd.h"

#include "vpx_dsp/txfm_common.h"

static VPX_FORCE_INLINE __m256i fdct_sat_track(__m256i v, __m256i *max_abs) {
  *max_abs = _mm256_max_epu16(*max_abs, _mm256_abs_epi16(v));
  return v;
}

static VPX_FORCE_INLINE __m256i fdct_adds_epi16(__m256i a, __m256i b,
                                                __m256i *max_abs) {
  return fdct_sat_track(_mm256_adds_epi16(a, b), max_abs);
}

static VPX_FORCE_INLINE __m256i fdct_subs_epi16(__m256i a, __m256i b,
                                                __m256i *max_abs) {
  return fdct_sat_track(_mm256_subs_epi16(a, b), max_abs);
}

#if CONFIG_VP9_HIGHBITDEPTH
// Unsigned max_abs >= 0x7fff catches any saturating op reaching
// +32767/-32768 (or pre-shift |in| >= 8192).
static VPX_FORCE_INLINE int fdct_has_saturated(__m256i max_abs) {
  const __m256i sat_thresh = _mm256_set1_epi16(0x7fff);
  const __m256i sat =
      _mm256_cmpeq_epi16(_mm256_min_epu16(max_abs, sat_thresh), sat_thresh);
  return _mm256_movemask_epi8(sat) != 0;
}

static VPX_FORCE_INLINE __m256i fdct_packs_epi32(__m256i a, __m256i b,
                                                 __m256i *max_abs) {
  return fdct_sat_track(_mm256_packs_epi32(a, b), max_abs);
}

static VPX_FORCE_INLINE __m256i fdct_slli2_epi16(__m256i a,
                                                 __m256i *max_pre_shift) {
  *max_pre_shift = _mm256_max_epu16(*max_pre_shift, _mm256_abs_epi16(a));
  return _mm256_slli_epi16(a, 2);
}
#endif  // CONFIG_VP9_HIGHBITDEPTH

static VPX_FORCE_INLINE void load_buffer_16bit_to_16bit_avx2(
    const int16_t *in, int stride, __m256i *out, int out_size, int pass,
    __m256i *max_abs, int highbd) {
  int i;
  const __m256i kOne = _mm256_set1_epi16(1);
  if (pass == 0) {
    __m256i max_in = _mm256_setzero_si256();
    for (i = 0; i < out_size; i++) {
      out[i] = _mm256_loadu_si256((const __m256i *)(in + i * stride));
      if (highbd) {
        max_in = _mm256_max_epu16(max_in, _mm256_abs_epi16(out[i]));
      }
      // x = x << 2
      out[i] = _mm256_slli_epi16(out[i], 2);
    }
    if (highbd) {
      // Saturating u16 + 0x5fff maps |in| >= 8192 (0x2000, including -32768
      // whose abs is 0x8000) to >= 0x7fff before << 2 overflows int16_t.
      *max_abs = _mm256_max_epu16(
          *max_abs, _mm256_adds_epu16(max_in, _mm256_set1_epi16(0x5fff)));
    }
  } else {
    for (i = 0; i < out_size; i++) {
      out[i] = _mm256_loadu_si256((const __m256i *)(in + i * 16));
      // x = (x + 1) >> 2
      out[i] = _mm256_add_epi16(out[i], kOne);
      out[i] = _mm256_srai_epi16(out[i], 2);
    }
  }
}

static INLINE void transpose2_8x8_avx2(const __m256i *const in,
                                       __m256i *const out) {
  int i;
  __m256i t[16], u[16];
  // (1st, 2nd) ==> (lo, hi)
  //   (0, 1)   ==>  (0, 1)
  //   (2, 3)   ==>  (2, 3)
  //   (4, 5)   ==>  (4, 5)
  //   (6, 7)   ==>  (6, 7)
  for (i = 0; i < 4; i++) {
    t[2 * i] = _mm256_unpacklo_epi16(in[2 * i], in[2 * i + 1]);
    t[2 * i + 1] = _mm256_unpackhi_epi16(in[2 * i], in[2 * i + 1]);
  }

  // (1st, 2nd) ==> (lo, hi)
  //   (0, 2)   ==>  (0, 2)
  //   (1, 3)   ==>  (1, 3)
  //   (4, 6)   ==>  (4, 6)
  //   (5, 7)   ==>  (5, 7)
  for (i = 0; i < 2; i++) {
    u[i] = _mm256_unpacklo_epi32(t[i], t[i + 2]);
    u[i + 2] = _mm256_unpackhi_epi32(t[i], t[i + 2]);

    u[i + 4] = _mm256_unpacklo_epi32(t[i + 4], t[i + 6]);
    u[i + 6] = _mm256_unpackhi_epi32(t[i + 4], t[i + 6]);
  }

  // (1st, 2nd) ==> (lo, hi)
  //   (0, 4)   ==>  (0, 1)
  //   (1, 5)   ==>  (4, 5)
  //   (2, 6)   ==>  (2, 3)
  //   (3, 7)   ==>  (6, 7)
  for (i = 0; i < 2; i++) {
    out[2 * i] = _mm256_unpacklo_epi64(u[2 * i], u[2 * i + 4]);
    out[2 * i + 1] = _mm256_unpackhi_epi64(u[2 * i], u[2 * i + 4]);

    out[2 * i + 4] = _mm256_unpacklo_epi64(u[2 * i + 1], u[2 * i + 5]);
    out[2 * i + 5] = _mm256_unpackhi_epi64(u[2 * i + 1], u[2 * i + 5]);
  }
}

static INLINE void transpose_16bit_16x16_avx2(const __m256i *const in,
                                              __m256i *const out) {
  __m256i t[16];

#define LOADL(idx)                                                            \
  t[idx] = _mm256_castsi128_si256(_mm_load_si128((__m128i const *)&in[idx])); \
  t[idx] = _mm256_inserti128_si256(                                           \
      t[idx], _mm_load_si128((__m128i const *)&in[idx + 8]), 1);

#define LOADR(idx)                                                           \
  t[8 + idx] =                                                               \
      _mm256_castsi128_si256(_mm_load_si128((__m128i const *)&in[idx] + 1)); \
  t[8 + idx] = _mm256_inserti128_si256(                                      \
      t[8 + idx], _mm_load_si128((__m128i const *)&in[idx + 8] + 1), 1);

  // load left 8x16
  LOADL(0)
  LOADL(1)
  LOADL(2)
  LOADL(3)
  LOADL(4)
  LOADL(5)
  LOADL(6)
  LOADL(7)

  // load right 8x16
  LOADR(0)
  LOADR(1)
  LOADR(2)
  LOADR(3)
  LOADR(4)
  LOADR(5)
  LOADR(6)
  LOADR(7)

  // get the top 16x8 result
  transpose2_8x8_avx2(t, out);
  // get the bottom 16x8 result
  transpose2_8x8_avx2(&t[8], &out[8]);
}

static INLINE void store_buffer_16bit_to_16bit_w16_avx2(const __m256i *const in,
                                                        int16_t *out,
                                                        const int stride,
                                                        const int out_size) {
  int i;
  for (i = 0; i < out_size; ++i) {
    _mm256_storeu_si256((__m256i *)(out), in[i]);
    out += stride;
  }
}

// Store 16 16-bit values. Sign extend the values when tran_low_t is 32-bit.
static INLINE void store_buffer_16bit_to_32bit_w16_avx2(const __m256i *const in,
                                                        tran_low_t *out,
                                                        const int stride,
                                                        const int out_size) {
#if CONFIG_VP9_HIGHBITDEPTH
  int i;
  for (i = 0; i < out_size; ++i) {
    const __m256i lo = _mm256_cvtepi16_epi32(_mm256_castsi256_si128(in[i]));
    const __m256i hi =
        _mm256_cvtepi16_epi32(_mm256_extracti128_si256(in[i], 1));
    _mm256_storeu_si256((__m256i *)(out), lo);
    _mm256_storeu_si256((__m256i *)(out + 8), hi);
    out += stride;
  }
#else
  store_buffer_16bit_to_16bit_w16_avx2(in, out, stride, out_size);
#endif  // CONFIG_VP9_HIGHBITDEPTH
}

#define PAIR256_SET_EPI16(a, b)                                            \
  _mm256_set_epi16((int16_t)(b), (int16_t)(a), (int16_t)(b), (int16_t)(a), \
                   (int16_t)(b), (int16_t)(a), (int16_t)(b), (int16_t)(a), \
                   (int16_t)(b), (int16_t)(a), (int16_t)(b), (int16_t)(a), \
                   (int16_t)(b), (int16_t)(a), (int16_t)(b), (int16_t)(a))

static INLINE __m256i mult256_round_shift(const __m256i *pin0,
                                          const __m256i *pin1,
                                          const __m256i *pmultiplier,
                                          const __m256i *prounding,
                                          const int shift) {
  const __m256i u0 = _mm256_madd_epi16(*pin0, *pmultiplier);
  const __m256i u1 = _mm256_madd_epi16(*pin1, *pmultiplier);
  const __m256i v0 = _mm256_add_epi32(u0, *prounding);
  const __m256i v1 = _mm256_add_epi32(u1, *prounding);
  const __m256i w0 = _mm256_srai_epi32(v0, shift);
  const __m256i w1 = _mm256_srai_epi32(v1, shift);
  return _mm256_packs_epi32(w0, w1);
}

static VPX_FORCE_INLINE __m256i mult256_round_shift_impl(
    const __m256i *pin0, const __m256i *pin1, const __m256i *pmultiplier,
    const __m256i *prounding, const int shift, __m256i *max_abs, int highbd) {
  const __m256i res =
      mult256_round_shift(pin0, pin1, pmultiplier, prounding, shift);
  if (highbd) {
    fdct_sat_track(res, max_abs);
  }
  return res;
}

#define ADD256_EPI16(a, b, max_abs, highbd) \
  ((highbd) ? fdct_adds_epi16((a), (b), (max_abs)) : _mm256_add_epi16((a), (b)))
#define SUB256_EPI16(a, b, max_abs, highbd) \
  ((highbd) ? fdct_subs_epi16((a), (b), (max_abs)) : _mm256_sub_epi16((a), (b)))
#define MULT256_ROUND_SHIFT(pin0, pin1, pmult, pround, shift, max_abs, highbd) \
  mult256_round_shift_impl((pin0), (pin1), (pmult), (pround), (shift),         \
                           (max_abs), (highbd))

static VPX_FORCE_INLINE void fdct16x16_1D_avx2(__m256i *input, __m256i *output,
                                               __m256i *max_abs, int highbd) {
  int i;
  __m256i step2[4];
  __m256i in[8];
  __m256i step1[8];
  __m256i step3[8];

  const __m256i k__cospi_p16_p16 = _mm256_set1_epi16(cospi_16_64);
  const __m256i k__cospi_p16_m16 = PAIR256_SET_EPI16(cospi_16_64, -cospi_16_64);
  const __m256i k__cospi_p24_p08 = PAIR256_SET_EPI16(cospi_24_64, cospi_8_64);
  const __m256i k__cospi_p08_m24 = PAIR256_SET_EPI16(cospi_8_64, -cospi_24_64);
  const __m256i k__cospi_m08_p24 = PAIR256_SET_EPI16(-cospi_8_64, cospi_24_64);
  const __m256i k__cospi_p28_p04 = PAIR256_SET_EPI16(cospi_28_64, cospi_4_64);
  const __m256i k__cospi_m04_p28 = PAIR256_SET_EPI16(-cospi_4_64, cospi_28_64);
  const __m256i k__cospi_p12_p20 = PAIR256_SET_EPI16(cospi_12_64, cospi_20_64);
  const __m256i k__cospi_m20_p12 = PAIR256_SET_EPI16(-cospi_20_64, cospi_12_64);
  const __m256i k__cospi_p30_p02 = PAIR256_SET_EPI16(cospi_30_64, cospi_2_64);
  const __m256i k__cospi_p14_p18 = PAIR256_SET_EPI16(cospi_14_64, cospi_18_64);
  const __m256i k__cospi_m02_p30 = PAIR256_SET_EPI16(-cospi_2_64, cospi_30_64);
  const __m256i k__cospi_m18_p14 = PAIR256_SET_EPI16(-cospi_18_64, cospi_14_64);
  const __m256i k__cospi_p22_p10 = PAIR256_SET_EPI16(cospi_22_64, cospi_10_64);
  const __m256i k__cospi_p06_p26 = PAIR256_SET_EPI16(cospi_6_64, cospi_26_64);
  const __m256i k__cospi_m10_p22 = PAIR256_SET_EPI16(-cospi_10_64, cospi_22_64);
  const __m256i k__cospi_m26_p06 = PAIR256_SET_EPI16(-cospi_26_64, cospi_6_64);
  const __m256i k__DCT_CONST_ROUNDING = _mm256_set1_epi32(DCT_CONST_ROUNDING);

  // Calculate input for the first 8 results.
  for (i = 0; i < 8; i++) {
    in[i] = ADD256_EPI16(input[i], input[15 - i], max_abs, highbd);
  }

  // Calculate input for the next 8 results.
  for (i = 0; i < 8; i++) {
    step1[i] = SUB256_EPI16(input[7 - i], input[8 + i], max_abs, highbd);
  }

  // Work on the first eight values; fdct8(input, even_results);
  {
    // Add/subtract
    const __m256i q0 = ADD256_EPI16(in[0], in[7], max_abs, highbd);
    const __m256i q1 = ADD256_EPI16(in[1], in[6], max_abs, highbd);
    const __m256i q2 = ADD256_EPI16(in[2], in[5], max_abs, highbd);
    const __m256i q3 = ADD256_EPI16(in[3], in[4], max_abs, highbd);
    const __m256i q4 = SUB256_EPI16(in[3], in[4], max_abs, highbd);
    const __m256i q5 = SUB256_EPI16(in[2], in[5], max_abs, highbd);
    const __m256i q6 = SUB256_EPI16(in[1], in[6], max_abs, highbd);
    const __m256i q7 = SUB256_EPI16(in[0], in[7], max_abs, highbd);

    // Work on first four results
    {
      // Add/subtract
      const __m256i r0 = ADD256_EPI16(q0, q3, max_abs, highbd);
      const __m256i r1 = ADD256_EPI16(q1, q2, max_abs, highbd);
      const __m256i r2 = SUB256_EPI16(q1, q2, max_abs, highbd);
      const __m256i r3 = SUB256_EPI16(q0, q3, max_abs, highbd);

      // Interleave to do the multiply by constants which gets us
      // into 32 bits.
      {
        const __m256i t0 = _mm256_unpacklo_epi16(r0, r1);
        const __m256i t1 = _mm256_unpackhi_epi16(r0, r1);
        const __m256i t2 = _mm256_unpacklo_epi16(r2, r3);
        const __m256i t3 = _mm256_unpackhi_epi16(r2, r3);

        output[0] = MULT256_ROUND_SHIFT(&t0, &t1, &k__cospi_p16_p16,
                                        &k__DCT_CONST_ROUNDING, DCT_CONST_BITS,
                                        max_abs, highbd);
        output[8] = MULT256_ROUND_SHIFT(&t0, &t1, &k__cospi_p16_m16,
                                        &k__DCT_CONST_ROUNDING, DCT_CONST_BITS,
                                        max_abs, highbd);
        output[4] = MULT256_ROUND_SHIFT(&t2, &t3, &k__cospi_p24_p08,
                                        &k__DCT_CONST_ROUNDING, DCT_CONST_BITS,
                                        max_abs, highbd);
        output[12] = MULT256_ROUND_SHIFT(&t2, &t3, &k__cospi_m08_p24,
                                         &k__DCT_CONST_ROUNDING, DCT_CONST_BITS,
                                         max_abs, highbd);
      }
    }

    // Work on next four results
    {
      // Interleave to do the multiply by constants which gets us
      // into 32 bits.
      const __m256i d0 = _mm256_unpacklo_epi16(q6, q5);
      const __m256i d1 = _mm256_unpackhi_epi16(q6, q5);
      const __m256i r0 = MULT256_ROUND_SHIFT(&d0, &d1, &k__cospi_p16_m16,
                                             &k__DCT_CONST_ROUNDING,
                                             DCT_CONST_BITS, max_abs, highbd);
      const __m256i r1 = MULT256_ROUND_SHIFT(&d0, &d1, &k__cospi_p16_p16,
                                             &k__DCT_CONST_ROUNDING,
                                             DCT_CONST_BITS, max_abs, highbd);

      {
        // Add/subtract
        const __m256i x0 = ADD256_EPI16(q4, r0, max_abs, highbd);
        const __m256i x1 = SUB256_EPI16(q4, r0, max_abs, highbd);
        const __m256i x2 = SUB256_EPI16(q7, r1, max_abs, highbd);
        const __m256i x3 = ADD256_EPI16(q7, r1, max_abs, highbd);

        // Interleave to do the multiply by constants which gets us
        // into 32 bits.
        {
          const __m256i t0 = _mm256_unpacklo_epi16(x0, x3);
          const __m256i t1 = _mm256_unpackhi_epi16(x0, x3);
          const __m256i t2 = _mm256_unpacklo_epi16(x1, x2);
          const __m256i t3 = _mm256_unpackhi_epi16(x1, x2);
          output[2] = MULT256_ROUND_SHIFT(&t0, &t1, &k__cospi_p28_p04,
                                          &k__DCT_CONST_ROUNDING,
                                          DCT_CONST_BITS, max_abs, highbd);
          output[14] = MULT256_ROUND_SHIFT(&t0, &t1, &k__cospi_m04_p28,
                                           &k__DCT_CONST_ROUNDING,
                                           DCT_CONST_BITS, max_abs, highbd);
          output[10] = MULT256_ROUND_SHIFT(&t2, &t3, &k__cospi_p12_p20,
                                           &k__DCT_CONST_ROUNDING,
                                           DCT_CONST_BITS, max_abs, highbd);
          output[6] = MULT256_ROUND_SHIFT(&t2, &t3, &k__cospi_m20_p12,
                                          &k__DCT_CONST_ROUNDING,
                                          DCT_CONST_BITS, max_abs, highbd);
        }
      }
    }
  }
  // Work on the next eight values; step1 -> odd_results
  {  // step 2
    {
      const __m256i t0 = _mm256_unpacklo_epi16(step1[5], step1[2]);
      const __m256i t1 = _mm256_unpackhi_epi16(step1[5], step1[2]);
      const __m256i t2 = _mm256_unpacklo_epi16(step1[4], step1[3]);
      const __m256i t3 = _mm256_unpackhi_epi16(step1[4], step1[3]);
      step2[0] = MULT256_ROUND_SHIFT(&t0, &t1, &k__cospi_p16_m16,
                                     &k__DCT_CONST_ROUNDING, DCT_CONST_BITS,
                                     max_abs, highbd);
      step2[1] = MULT256_ROUND_SHIFT(&t2, &t3, &k__cospi_p16_m16,
                                     &k__DCT_CONST_ROUNDING, DCT_CONST_BITS,
                                     max_abs, highbd);
      step2[2] = MULT256_ROUND_SHIFT(&t0, &t1, &k__cospi_p16_p16,
                                     &k__DCT_CONST_ROUNDING, DCT_CONST_BITS,
                                     max_abs, highbd);
      step2[3] = MULT256_ROUND_SHIFT(&t2, &t3, &k__cospi_p16_p16,
                                     &k__DCT_CONST_ROUNDING, DCT_CONST_BITS,
                                     max_abs, highbd);
    }
    // step 3
    {
      step3[0] = ADD256_EPI16(step1[0], step2[1], max_abs, highbd);
      step3[1] = ADD256_EPI16(step1[1], step2[0], max_abs, highbd);
      step3[2] = SUB256_EPI16(step1[1], step2[0], max_abs, highbd);
      step3[3] = SUB256_EPI16(step1[0], step2[1], max_abs, highbd);
      step3[4] = SUB256_EPI16(step1[7], step2[3], max_abs, highbd);
      step3[5] = SUB256_EPI16(step1[6], step2[2], max_abs, highbd);
      step3[6] = ADD256_EPI16(step1[6], step2[2], max_abs, highbd);
      step3[7] = ADD256_EPI16(step1[7], step2[3], max_abs, highbd);
    }
    // step 4
    {
      const __m256i t0 = _mm256_unpacklo_epi16(step3[1], step3[6]);
      const __m256i t1 = _mm256_unpackhi_epi16(step3[1], step3[6]);
      const __m256i t2 = _mm256_unpacklo_epi16(step3[2], step3[5]);
      const __m256i t3 = _mm256_unpackhi_epi16(step3[2], step3[5]);
      step2[0] = MULT256_ROUND_SHIFT(&t0, &t1, &k__cospi_m08_p24,
                                     &k__DCT_CONST_ROUNDING, DCT_CONST_BITS,
                                     max_abs, highbd);
      step2[1] = MULT256_ROUND_SHIFT(&t2, &t3, &k__cospi_p24_p08,
                                     &k__DCT_CONST_ROUNDING, DCT_CONST_BITS,
                                     max_abs, highbd);
      step2[2] = MULT256_ROUND_SHIFT(&t0, &t1, &k__cospi_p24_p08,
                                     &k__DCT_CONST_ROUNDING, DCT_CONST_BITS,
                                     max_abs, highbd);
      step2[3] = MULT256_ROUND_SHIFT(&t2, &t3, &k__cospi_p08_m24,
                                     &k__DCT_CONST_ROUNDING, DCT_CONST_BITS,
                                     max_abs, highbd);
    }
    // step 5
    {
      step1[0] = ADD256_EPI16(step3[0], step2[0], max_abs, highbd);
      step1[1] = SUB256_EPI16(step3[0], step2[0], max_abs, highbd);
      step1[2] = ADD256_EPI16(step3[3], step2[1], max_abs, highbd);
      step1[3] = SUB256_EPI16(step3[3], step2[1], max_abs, highbd);
      step1[4] = SUB256_EPI16(step3[4], step2[3], max_abs, highbd);
      step1[5] = ADD256_EPI16(step3[4], step2[3], max_abs, highbd);
      step1[6] = SUB256_EPI16(step3[7], step2[2], max_abs, highbd);
      step1[7] = ADD256_EPI16(step3[7], step2[2], max_abs, highbd);
    }
    // step 6
    {
      const __m256i t0 = _mm256_unpacklo_epi16(step1[0], step1[7]);
      const __m256i t1 = _mm256_unpackhi_epi16(step1[0], step1[7]);
      const __m256i t2 = _mm256_unpacklo_epi16(step1[1], step1[6]);
      const __m256i t3 = _mm256_unpackhi_epi16(step1[1], step1[6]);
      output[1] = MULT256_ROUND_SHIFT(&t0, &t1, &k__cospi_p30_p02,
                                      &k__DCT_CONST_ROUNDING, DCT_CONST_BITS,
                                      max_abs, highbd);
      output[9] = MULT256_ROUND_SHIFT(&t2, &t3, &k__cospi_p14_p18,
                                      &k__DCT_CONST_ROUNDING, DCT_CONST_BITS,
                                      max_abs, highbd);
      output[15] = MULT256_ROUND_SHIFT(&t0, &t1, &k__cospi_m02_p30,
                                       &k__DCT_CONST_ROUNDING, DCT_CONST_BITS,
                                       max_abs, highbd);
      output[7] = MULT256_ROUND_SHIFT(&t2, &t3, &k__cospi_m18_p14,
                                      &k__DCT_CONST_ROUNDING, DCT_CONST_BITS,
                                      max_abs, highbd);
    }
    {
      const __m256i t0 = _mm256_unpacklo_epi16(step1[2], step1[5]);
      const __m256i t1 = _mm256_unpackhi_epi16(step1[2], step1[5]);
      const __m256i t2 = _mm256_unpacklo_epi16(step1[3], step1[4]);
      const __m256i t3 = _mm256_unpackhi_epi16(step1[3], step1[4]);
      output[5] = MULT256_ROUND_SHIFT(&t0, &t1, &k__cospi_p22_p10,
                                      &k__DCT_CONST_ROUNDING, DCT_CONST_BITS,
                                      max_abs, highbd);
      output[13] = MULT256_ROUND_SHIFT(&t2, &t3, &k__cospi_p06_p26,
                                       &k__DCT_CONST_ROUNDING, DCT_CONST_BITS,
                                       max_abs, highbd);
      output[11] = MULT256_ROUND_SHIFT(&t0, &t1, &k__cospi_m10_p22,
                                       &k__DCT_CONST_ROUNDING, DCT_CONST_BITS,
                                       max_abs, highbd);
      output[3] = MULT256_ROUND_SHIFT(&t2, &t3, &k__cospi_m26_p06,
                                      &k__DCT_CONST_ROUNDING, DCT_CONST_BITS,
                                      max_abs, highbd);
    }
  }
}

#undef ADD256_EPI16
#undef SUB256_EPI16
#undef MULT256_ROUND_SHIFT

static VPX_FORCE_INLINE void fdct16x16_2d_avx2(const int16_t *input,
                                               tran_low_t *output, int stride,
                                               int highbd) {
  int pass;
  DECLARE_ALIGNED(32, int16_t, intermediate[256]);
  const int16_t *in = input;
  __m256i buf0[16], buf1[16];
  __m256i max_abs = _mm256_setzero_si256();

  // Two transform and transpose passes
  // Process 16 columns (transposed rows in second pass) at a time.
  for (pass = 0; pass < 2; ++pass) {
    // Load and pre-condition input.
    load_buffer_16bit_to_16bit_avx2(in, stride, buf1, 16, pass, &max_abs,
                                    highbd);

    // Calculate dct for 16x16 values
    fdct16x16_1D_avx2(buf1, buf0, &max_abs, highbd);

    // Transpose the results.
    transpose_16bit_16x16_avx2(buf0, buf1);

    if (pass == 0) {
      store_buffer_16bit_to_16bit_w16_avx2(buf1, intermediate, 16, 16);
      // Setup in/out for next pass.
      in = intermediate;
    } else {
#if CONFIG_VP9_HIGHBITDEPTH
      if (highbd && fdct_has_saturated(max_abs)) {
        vpx_highbd_fdct16x16_c(input, output, stride);
        return;
      }
#endif  // CONFIG_VP9_HIGHBITDEPTH
      store_buffer_16bit_to_32bit_w16_avx2(buf1, output, 16, 16);
    }
  }
}

void vpx_fdct16x16_avx2(const int16_t *input, tran_low_t *output, int stride) {
  fdct16x16_2d_avx2(input, output, stride, 0);
}

#if CONFIG_VP9_HIGHBITDEPTH
void vpx_highbd_fdct16x16_avx2(const int16_t *input, tran_low_t *output,
                               int stride) {
  fdct16x16_2d_avx2(input, output, stride, 1);
}
#endif  // CONFIG_VP9_HIGHBITDEPTH

static INLINE void store_fdct32_row16_avx2(__m256i tr, int16_t *curr,
                                           int16_t *next) {
  _mm_storeu_si128((__m128i *)curr, _mm256_castsi256_si128(tr));
  _mm_storeu_si128((__m128i *)next, _mm256_extracti128_si256(tr, 1));
}

static INLINE void store_fdct32_row_tran_low_avx2(__m256i tr, tran_low_t *curr,
                                                  tran_low_t *next) {
#if CONFIG_VP9_HIGHBITDEPTH
  _mm256_storeu_si256((__m256i *)curr,
                      _mm256_cvtepi16_epi32(_mm256_castsi256_si128(tr)));
  _mm256_storeu_si256((__m256i *)next,
                      _mm256_cvtepi16_epi32(_mm256_extracti128_si256(tr, 1)));
#else
  store_fdct32_row16_avx2(tr, curr, next);
#endif  // CONFIG_VP9_HIGHBITDEPTH
}

#define DCT_HIGH_BIT_DEPTH 0
#define FDCT32x32_2D_AVX2 vpx_fdct32x32_rd_avx2
#define FDCT32x32_HIGH_PRECISION 0
#include "vpx_dsp/x86/fwd_dct32x32_impl_avx2.h"
#undef FDCT32x32_2D_AVX2
#undef FDCT32x32_HIGH_PRECISION
#undef DCT_HIGH_BIT_DEPTH

#define DCT_HIGH_BIT_DEPTH 0
#define FDCT32x32_2D_AVX2 vpx_fdct32x32_avx2
#define FDCT32x32_HIGH_PRECISION 1
#include "vpx_dsp/x86/fwd_dct32x32_impl_avx2.h"  // NOLINT
#undef FDCT32x32_2D_AVX2
#undef FDCT32x32_HIGH_PRECISION
#undef DCT_HIGH_BIT_DEPTH

#if CONFIG_VP9_HIGHBITDEPTH
#define DCT_HIGH_BIT_DEPTH 1
#define FDCT32x32_2D_AVX2 vpx_highbd_fdct32x32_rd_avx2
#define FDCT32x32_HIGH_PRECISION 0
#include "vpx_dsp/x86/fwd_dct32x32_impl_avx2.h"  // NOLINT
#undef FDCT32x32_2D_AVX2
#undef FDCT32x32_HIGH_PRECISION
#undef DCT_HIGH_BIT_DEPTH
#endif  // CONFIG_VP9_HIGHBITDEPTH

static INLINE __m256i pack_pair2_epi16(int16_t lo0, int16_t lo1, int16_t hi0,
                                       int16_t hi1) {
  return _mm256_setr_epi16(lo0, lo1, lo0, lo1, lo0, lo1, lo0, lo1, hi0, hi1,
                           hi0, hi1, hi0, hi1, hi0, hi1);
}

static INLINE __m256i pack_m128i_avx2(const __m128i lo, const __m128i hi) {
  return _mm256_inserti128_si256(_mm256_castsi128_si256(lo), hi, 1);
}

static INLINE void fdct8_butterfly2_avx2(const __m256i a, const __m256i b,
                                         const __m256i *c0, const __m256i *c1,
                                         const __m256i *rnd, __m256i *out0,
                                         __m256i *out1) {
  const __m256i lo = _mm256_unpacklo_epi16(a, b);
  const __m256i hi = _mm256_unpackhi_epi16(a, b);
  const __m256i p0_lo = _mm256_srai_epi32(
      _mm256_add_epi32(_mm256_madd_epi16(lo, *c0), *rnd), DCT_CONST_BITS);
  const __m256i p0_hi = _mm256_srai_epi32(
      _mm256_add_epi32(_mm256_madd_epi16(hi, *c0), *rnd), DCT_CONST_BITS);
  const __m256i p1_lo = _mm256_srai_epi32(
      _mm256_add_epi32(_mm256_madd_epi16(lo, *c1), *rnd), DCT_CONST_BITS);
  const __m256i p1_hi = _mm256_srai_epi32(
      _mm256_add_epi32(_mm256_madd_epi16(hi, *c1), *rnd), DCT_CONST_BITS);
  *out0 = _mm256_packs_epi32(p0_lo, p0_hi);
  *out1 = _mm256_packs_epi32(p1_lo, p1_hi);
}

// Performs 1D 8-point FDCT on 8 packed rows in[0..3]:
// { [r0 | r1], [r7 | r6], [r3 | r2], [r4 | r5] }.
// Outputs out[0..3] = { [r0 | r4], [r1 | r5], [r2 | r6], [r3 | r7] }.
static INLINE void fdct8x8_1d_avx2(const __m256i *in, int pass, __m256i *out) {
  const __m256i k2Cospi16 = _mm256_set1_epi16((int16_t)(2 * cospi_16_64));
  const __m256i kCos0 =
      pack_pair2_epi16(cospi_16_64, cospi_16_64, cospi_24_64, cospi_8_64);
  const __m256i kCos1 =
      pack_pair2_epi16(cospi_16_64, -cospi_16_64, -cospi_8_64, cospi_24_64);
  const __m256i kCos2 =
      pack_pair2_epi16(cospi_28_64, cospi_4_64, cospi_12_64, cospi_20_64);
  const __m256i kCos3 =
      pack_pair2_epi16(-cospi_4_64, cospi_28_64, -cospi_20_64, cospi_12_64);
  const __m256i kRnd = _mm256_set1_epi32(DCT_CONST_ROUNDING);

  __m256i s01 = _mm256_add_epi16(in[0], in[1]);
  __m256i s32 = _mm256_add_epi16(in[2], in[3]);
  __m256i s76 = _mm256_sub_epi16(in[0], in[1]);
  __m256i s45 = _mm256_sub_epi16(in[2], in[3]);
  __m256i x01, x32, a_e, b_e, y02, y46, t23_arg, t23, s47, sum_o, sub_o;
  __m256i a_o, b_o, y15, y73;

  if (pass == 0) {
    s01 = _mm256_slli_epi16(s01, 2);
    s32 = _mm256_slli_epi16(s32, 2);
    s76 = _mm256_slli_epi16(s76, 2);
    s45 = _mm256_slli_epi16(s45, 2);
  }

  x01 = _mm256_add_epi16(s01, s32);  // [x0 | x1]
  x32 = _mm256_sub_epi16(s01, s32);  // [x3 | x2]
  a_e = _mm256_permute2x128_si256(x01, x32, 0x30);
  b_e = _mm256_permute2x128_si256(x01, x32, 0x21);
  fdct8_butterfly2_avx2(a_e, b_e, &kCos0, &kCos1, &kRnd, &y02, &y46);

  t23_arg = _mm256_permute2x128_si256(_mm256_sub_epi16(s76, s45),
                                      _mm256_add_epi16(s76, s45), 0x31);
  t23 = _mm256_mulhrs_epi16(t23_arg, k2Cospi16);
  s47 = _mm256_permute2x128_si256(s45, s76, 0x20);
  sum_o = _mm256_add_epi16(s47, t23);  // [x0 | x3]
  sub_o = _mm256_sub_epi16(s47, t23);  // [x1 | x2]
  a_o = _mm256_permute2x128_si256(sum_o, sub_o, 0x20);
  b_o = _mm256_permute2x128_si256(sum_o, sub_o, 0x31);
  fdct8_butterfly2_avx2(a_o, b_o, &kCos2, &kCos3, &kRnd, &y15, &y73);

  out[0] = _mm256_permute2x128_si256(y02, y46, 0x20);  // [r0 | r4]
  out[1] = y15;                                        // [r1 | r5]
  out[2] = _mm256_permute2x128_si256(y02, y46, 0x31);  // [r2 | r6]
  out[3] = _mm256_permute2x128_si256(y73, y73, 0x01);  // [r3 | r7]
}

// Transposes in[0..3] = { [r0|r4], [r1|r5], [r2|r6], [r3|r7] } into
// 64-bit-paired columns b[0..3] where permute4x64(b[k], 0xD8) =
// [c_{2k}|c_{2k+1}].
static INLINE void transpose_8x8_half_avx2(const __m256i *in, __m256i *b) {
  const __m256i a0 = _mm256_unpacklo_epi16(in[0], in[1]);
  const __m256i a1 = _mm256_unpackhi_epi16(in[0], in[1]);
  const __m256i a2 = _mm256_unpacklo_epi16(in[2], in[3]);
  const __m256i a3 = _mm256_unpackhi_epi16(in[2], in[3]);
  b[0] = _mm256_unpacklo_epi32(a0, a2);
  b[1] = _mm256_unpackhi_epi32(a0, a2);
  b[2] = _mm256_unpacklo_epi32(a1, a3);
  b[3] = _mm256_unpackhi_epi32(a1, a3);
}

static INLINE void store_fdct8_pair_avx2(__m256i pair, tran_low_t *out) {
  const __m256i sign = _mm256_srai_epi16(pair, 15);
  const __m256i res = _mm256_srai_epi16(_mm256_sub_epi16(pair, sign), 1);
#if CONFIG_VP9_HIGHBITDEPTH
  _mm256_storeu_si256((__m256i *)out,
                      _mm256_cvtepi16_epi32(_mm256_castsi256_si128(res)));
  _mm256_storeu_si256((__m256i *)(out + 8),
                      _mm256_cvtepi16_epi32(_mm256_extracti128_si256(res, 1)));
#else
  _mm256_storeu_si256((__m256i *)out, res);
#endif
}

void vpx_fdct8x8_avx2(const int16_t *input, tran_low_t *output, int stride) {
  __m256i in[4], p0[4], p1[4], b[4];
  int i;

  assert(input != NULL && output != NULL);

  in[0] =
      pack_m128i_avx2(_mm_loadu_si128((const __m128i *)(input + 0 * stride)),
                      _mm_loadu_si128((const __m128i *)(input + 1 * stride)));
  in[1] =
      pack_m128i_avx2(_mm_loadu_si128((const __m128i *)(input + 7 * stride)),
                      _mm_loadu_si128((const __m128i *)(input + 6 * stride)));
  in[2] =
      pack_m128i_avx2(_mm_loadu_si128((const __m128i *)(input + 3 * stride)),
                      _mm_loadu_si128((const __m128i *)(input + 2 * stride)));
  in[3] =
      pack_m128i_avx2(_mm_loadu_si128((const __m128i *)(input + 4 * stride)),
                      _mm_loadu_si128((const __m128i *)(input + 5 * stride)));

  fdct8x8_1d_avx2(in, 0, p0);
  transpose_8x8_half_avx2(p0, b);

  in[0] = _mm256_permute4x64_epi64(b[0], 0xD8);  // [c0 | c1]
  in[1] = _mm256_permute4x64_epi64(b[3], 0x8D);  // [c7 | c6]
  in[2] = _mm256_permute4x64_epi64(b[1], 0x8D);  // [c3 | c2]
  in[3] = _mm256_permute4x64_epi64(b[2], 0xD8);  // [c4 | c5]

  fdct8x8_1d_avx2(in, 1, p1);
  transpose_8x8_half_avx2(p1, b);

  for (i = 0; i < 4; ++i) {
    store_fdct8_pair_avx2(_mm256_permute4x64_epi64(b[i], 0xD8),
                          output + i * 16);
  }
}

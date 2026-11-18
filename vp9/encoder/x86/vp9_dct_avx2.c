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
#include "./vpx_dsp_rtcd.h"
#include "vp9/common/vp9_enums.h"
#include "vpx/vpx_integer.h"
#include "vpx_dsp/txfm_common.h"
#include "vpx_dsp/x86/txfm_common_avx2.h"
#include "vpx_ports/compiler_attributes.h"

#define PAIR256_SET_EPI16(a, b)                                            \
  _mm256_set_epi16((int16_t)(b), (int16_t)(a), (int16_t)(b), (int16_t)(a), \
                   (int16_t)(b), (int16_t)(a), (int16_t)(b), (int16_t)(a), \
                   (int16_t)(b), (int16_t)(a), (int16_t)(b), (int16_t)(a), \
                   (int16_t)(b), (int16_t)(a), (int16_t)(b), (int16_t)(a))

static VPX_FORCE_INLINE void load_buffer_16x16_avx2(const int16_t *input,
                                                    __m256i *in, int stride) {
  int i;
  for (i = 0; i < 16; ++i) {
    in[i] = _mm256_slli_epi16(
        _mm256_loadu_si256((const __m256i *)(input + i * stride)), 2);
  }
}

static VPX_FORCE_INLINE void write_buffer_16x16_avx2(tran_low_t *output,
                                                     const __m256i *res) {
  int i;
  for (i = 0; i < 16; ++i) {
#if CONFIG_VP9_HIGHBITDEPTH
    const __m256i lo = _mm256_cvtepi16_epi32(_mm256_castsi256_si128(res[i]));
    const __m256i hi =
        _mm256_cvtepi16_epi32(_mm256_extracti128_si256(res[i], 1));
    _mm256_storeu_si256((__m256i *)(output + i * 16), lo);
    _mm256_storeu_si256((__m256i *)(output + i * 16 + 8), hi);
#else
    _mm256_storeu_si256((__m256i *)(output + i * 16), res[i]);
#endif  // CONFIG_VP9_HIGHBITDEPTH
  }
}

static VPX_FORCE_INLINE void right_shift_16x16_avx2(__m256i *res) {
  const __m256i kOne = _mm256_set1_epi16(1);
  int i;
  for (i = 0; i < 16; ++i) {
    const __m256i sign = _mm256_srai_epi16(res[i], 15);
    res[i] = _mm256_add_epi16(res[i], kOne);
    res[i] = _mm256_sub_epi16(res[i], sign);
    res[i] = _mm256_srai_epi16(res[i], 2);
  }
}

static VPX_FORCE_INLINE void transpose2_8x8_avx2(const __m256i *in,
                                                 __m256i *out) {
  __m256i t[8], u[8];
  int i;
  for (i = 0; i < 4; ++i) {
    t[2 * i] = _mm256_unpacklo_epi16(in[2 * i], in[2 * i + 1]);
    t[2 * i + 1] = _mm256_unpackhi_epi16(in[2 * i], in[2 * i + 1]);
  }
  for (i = 0; i < 2; ++i) {
    u[i] = _mm256_unpacklo_epi32(t[i], t[i + 2]);
    u[i + 2] = _mm256_unpackhi_epi32(t[i], t[i + 2]);
    u[i + 4] = _mm256_unpacklo_epi32(t[i + 4], t[i + 6]);
    u[i + 6] = _mm256_unpackhi_epi32(t[i + 4], t[i + 6]);
  }
  for (i = 0; i < 2; ++i) {
    out[2 * i] = _mm256_unpacklo_epi64(u[2 * i], u[2 * i + 4]);
    out[2 * i + 1] = _mm256_unpackhi_epi64(u[2 * i], u[2 * i + 4]);
    out[2 * i + 4] = _mm256_unpacklo_epi64(u[2 * i + 1], u[2 * i + 5]);
    out[2 * i + 5] = _mm256_unpackhi_epi64(u[2 * i + 1], u[2 * i + 5]);
  }
}

static VPX_FORCE_INLINE void transpose_16bit_16x16_avx2(__m256i *in) {
  __m256i t[16];
  int i;
  for (i = 0; i < 8; ++i) {
    t[i] = _mm256_permute2x128_si256(in[i], in[i + 8], 0x20);
    t[8 + i] = _mm256_permute2x128_si256(in[i], in[i + 8], 0x31);
  }
  transpose2_8x8_avx2(t, in);
  transpose2_8x8_avx2(&t[8], &in[8]);
}

static VPX_FORCE_INLINE __m256i
add_round_shift_pack_avx2(__m256i a0, __m256i a1, const __m256i *rounding) {
  const __m256i v0 = _mm256_add_epi32(a0, *rounding);
  const __m256i v1 = _mm256_add_epi32(a1, *rounding);
  return _mm256_packs_epi32(_mm256_srai_epi32(v0, DCT_CONST_BITS),
                            _mm256_srai_epi32(v1, DCT_CONST_BITS));
}

static VPX_FORCE_INLINE __m256i madd_round_shift_avx2(__m256i u0, __m256i u1,
                                                      __m256i k,
                                                      const __m256i *rounding) {
  return add_round_shift_pack_avx2(_mm256_madd_epi16(u0, k),
                                   _mm256_madd_epi16(u1, k), rounding);
}

static void fdct16_16col_avx2(__m256i *in) {
  __m256i i[8], s[8], p[8], t[8], u[8];
  const __m256i k__cospi_p16_p16 = _mm256_set1_epi16(cospi_16_64);
  const __m256i k__cospi_p16_m16 = PAIR256_SET_EPI16(cospi_16_64, -cospi_16_64);
  const __m256i k__cospi_m16_p16 = PAIR256_SET_EPI16(-cospi_16_64, cospi_16_64);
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
  int k;

  // stage 1
  for (k = 0; k < 8; ++k) {
    i[k] = _mm256_add_epi16(in[k], in[15 - k]);
    s[k] = _mm256_sub_epi16(in[7 - k], in[8 + k]);
  }

  for (k = 0; k < 4; ++k) {
    p[k] = _mm256_add_epi16(i[k], i[7 - k]);
    p[7 - k] = _mm256_sub_epi16(i[k], i[7 - k]);
  }

  u[0] = _mm256_add_epi16(p[0], p[3]);
  u[1] = _mm256_add_epi16(p[1], p[2]);
  u[2] = _mm256_sub_epi16(p[1], p[2]);
  u[3] = _mm256_sub_epi16(p[0], p[3]);

  {
    const __m256i v0 = _mm256_unpacklo_epi16(u[0], u[1]);
    const __m256i v1 = _mm256_unpackhi_epi16(u[0], u[1]);
    const __m256i v2 = _mm256_unpacklo_epi16(u[2], u[3]);
    const __m256i v3 = _mm256_unpackhi_epi16(u[2], u[3]);

    in[0] =
        madd_round_shift_avx2(v0, v1, k__cospi_p16_p16, &k__DCT_CONST_ROUNDING);
    in[8] =
        madd_round_shift_avx2(v0, v1, k__cospi_p16_m16, &k__DCT_CONST_ROUNDING);
    in[4] =
        madd_round_shift_avx2(v2, v3, k__cospi_p24_p08, &k__DCT_CONST_ROUNDING);
    in[12] =
        madd_round_shift_avx2(v2, v3, k__cospi_m08_p24, &k__DCT_CONST_ROUNDING);
  }

  {
    const __m256i u0 = _mm256_unpacklo_epi16(p[5], p[6]);
    const __m256i u1 = _mm256_unpackhi_epi16(p[5], p[6]);
    const __m256i r0 =
        madd_round_shift_avx2(u0, u1, k__cospi_m16_p16, &k__DCT_CONST_ROUNDING);
    const __m256i r1 =
        madd_round_shift_avx2(u0, u1, k__cospi_p16_p16, &k__DCT_CONST_ROUNDING);

    t[0] = _mm256_add_epi16(p[4], r0);
    t[1] = _mm256_sub_epi16(p[4], r0);
    t[2] = _mm256_sub_epi16(p[7], r1);
    t[3] = _mm256_add_epi16(p[7], r1);
  }

  {
    const __m256i u0 = _mm256_unpacklo_epi16(t[0], t[3]);
    const __m256i u1 = _mm256_unpackhi_epi16(t[0], t[3]);
    const __m256i u2 = _mm256_unpacklo_epi16(t[1], t[2]);
    const __m256i u3 = _mm256_unpackhi_epi16(t[1], t[2]);

    in[2] =
        madd_round_shift_avx2(u0, u1, k__cospi_p28_p04, &k__DCT_CONST_ROUNDING);
    in[10] =
        madd_round_shift_avx2(u2, u3, k__cospi_p12_p20, &k__DCT_CONST_ROUNDING);
    in[6] =
        madd_round_shift_avx2(u2, u3, k__cospi_m20_p12, &k__DCT_CONST_ROUNDING);
    in[14] =
        madd_round_shift_avx2(u0, u1, k__cospi_m04_p28, &k__DCT_CONST_ROUNDING);
  }

  // stage 2
  {
    const __m256i u0 = _mm256_unpacklo_epi16(s[2], s[5]);
    const __m256i u1 = _mm256_unpackhi_epi16(s[2], s[5]);
    const __m256i u2 = _mm256_unpacklo_epi16(s[3], s[4]);
    const __m256i u3 = _mm256_unpackhi_epi16(s[3], s[4]);

    t[2] =
        madd_round_shift_avx2(u0, u1, k__cospi_m16_p16, &k__DCT_CONST_ROUNDING);
    t[3] =
        madd_round_shift_avx2(u2, u3, k__cospi_m16_p16, &k__DCT_CONST_ROUNDING);
    t[4] =
        madd_round_shift_avx2(u2, u3, k__cospi_p16_p16, &k__DCT_CONST_ROUNDING);
    t[5] =
        madd_round_shift_avx2(u0, u1, k__cospi_p16_p16, &k__DCT_CONST_ROUNDING);
  }

  // stage 3
  p[0] = _mm256_add_epi16(s[0], t[3]);
  p[1] = _mm256_add_epi16(s[1], t[2]);
  p[2] = _mm256_sub_epi16(s[1], t[2]);
  p[3] = _mm256_sub_epi16(s[0], t[3]);
  p[4] = _mm256_sub_epi16(s[7], t[4]);
  p[5] = _mm256_sub_epi16(s[6], t[5]);
  p[6] = _mm256_add_epi16(s[6], t[5]);
  p[7] = _mm256_add_epi16(s[7], t[4]);

  // stage 4
  {
    const __m256i u0 = _mm256_unpacklo_epi16(p[1], p[6]);
    const __m256i u1 = _mm256_unpackhi_epi16(p[1], p[6]);
    const __m256i u2 = _mm256_unpacklo_epi16(p[2], p[5]);
    const __m256i u3 = _mm256_unpackhi_epi16(p[2], p[5]);

    t[1] =
        madd_round_shift_avx2(u0, u1, k__cospi_m08_p24, &k__DCT_CONST_ROUNDING);
    t[2] =
        madd_round_shift_avx2(u2, u3, k__cospi_p24_p08, &k__DCT_CONST_ROUNDING);
    t[5] =
        madd_round_shift_avx2(u2, u3, k__cospi_p08_m24, &k__DCT_CONST_ROUNDING);
    t[6] =
        madd_round_shift_avx2(u0, u1, k__cospi_p24_p08, &k__DCT_CONST_ROUNDING);
  }

  // stage 5
  s[0] = _mm256_add_epi16(p[0], t[1]);
  s[1] = _mm256_sub_epi16(p[0], t[1]);
  s[2] = _mm256_add_epi16(p[3], t[2]);
  s[3] = _mm256_sub_epi16(p[3], t[2]);
  s[4] = _mm256_sub_epi16(p[4], t[5]);
  s[5] = _mm256_add_epi16(p[4], t[5]);
  s[6] = _mm256_sub_epi16(p[7], t[6]);
  s[7] = _mm256_add_epi16(p[7], t[6]);

  // stage 6
  u[0] = _mm256_unpacklo_epi16(s[0], s[7]);
  u[1] = _mm256_unpackhi_epi16(s[0], s[7]);
  u[2] = _mm256_unpacklo_epi16(s[1], s[6]);
  u[3] = _mm256_unpackhi_epi16(s[1], s[6]);
  u[4] = _mm256_unpacklo_epi16(s[2], s[5]);
  u[5] = _mm256_unpackhi_epi16(s[2], s[5]);
  u[6] = _mm256_unpacklo_epi16(s[3], s[4]);
  u[7] = _mm256_unpackhi_epi16(s[3], s[4]);

  in[1] = madd_round_shift_avx2(u[0], u[1], k__cospi_p30_p02,
                                &k__DCT_CONST_ROUNDING);
  in[9] = madd_round_shift_avx2(u[2], u[3], k__cospi_p14_p18,
                                &k__DCT_CONST_ROUNDING);
  in[5] = madd_round_shift_avx2(u[4], u[5], k__cospi_p22_p10,
                                &k__DCT_CONST_ROUNDING);
  in[13] = madd_round_shift_avx2(u[6], u[7], k__cospi_p06_p26,
                                 &k__DCT_CONST_ROUNDING);
  in[3] = madd_round_shift_avx2(u[6], u[7], k__cospi_m26_p06,
                                &k__DCT_CONST_ROUNDING);
  in[11] = madd_round_shift_avx2(u[4], u[5], k__cospi_m10_p22,
                                 &k__DCT_CONST_ROUNDING);
  in[7] = madd_round_shift_avx2(u[2], u[3], k__cospi_m18_p14,
                                &k__DCT_CONST_ROUNDING);
  in[15] = madd_round_shift_avx2(u[0], u[1], k__cospi_m02_p30,
                                 &k__DCT_CONST_ROUNDING);
}

static void fadst16_16col_avx2(__m256i *in) {
  __m256i s[16], x[16], u[16], v[32];
  const __m256i k__cospi_p01_p31 = PAIR256_SET_EPI16(cospi_1_64, cospi_31_64);
  const __m256i k__cospi_p31_m01 = PAIR256_SET_EPI16(cospi_31_64, -cospi_1_64);
  const __m256i k__cospi_p05_p27 = PAIR256_SET_EPI16(cospi_5_64, cospi_27_64);
  const __m256i k__cospi_p27_m05 = PAIR256_SET_EPI16(cospi_27_64, -cospi_5_64);
  const __m256i k__cospi_p09_p23 = PAIR256_SET_EPI16(cospi_9_64, cospi_23_64);
  const __m256i k__cospi_p23_m09 = PAIR256_SET_EPI16(cospi_23_64, -cospi_9_64);
  const __m256i k__cospi_p13_p19 = PAIR256_SET_EPI16(cospi_13_64, cospi_19_64);
  const __m256i k__cospi_p19_m13 = PAIR256_SET_EPI16(cospi_19_64, -cospi_13_64);
  const __m256i k__cospi_p17_p15 = PAIR256_SET_EPI16(cospi_17_64, cospi_15_64);
  const __m256i k__cospi_p15_m17 = PAIR256_SET_EPI16(cospi_15_64, -cospi_17_64);
  const __m256i k__cospi_p21_p11 = PAIR256_SET_EPI16(cospi_21_64, cospi_11_64);
  const __m256i k__cospi_p11_m21 = PAIR256_SET_EPI16(cospi_11_64, -cospi_21_64);
  const __m256i k__cospi_p25_p07 = PAIR256_SET_EPI16(cospi_25_64, cospi_7_64);
  const __m256i k__cospi_p07_m25 = PAIR256_SET_EPI16(cospi_7_64, -cospi_25_64);
  const __m256i k__cospi_p29_p03 = PAIR256_SET_EPI16(cospi_29_64, cospi_3_64);
  const __m256i k__cospi_p03_m29 = PAIR256_SET_EPI16(cospi_3_64, -cospi_29_64);
  const __m256i k__cospi_p04_p28 = PAIR256_SET_EPI16(cospi_4_64, cospi_28_64);
  const __m256i k__cospi_p28_m04 = PAIR256_SET_EPI16(cospi_28_64, -cospi_4_64);
  const __m256i k__cospi_p20_p12 = PAIR256_SET_EPI16(cospi_20_64, cospi_12_64);
  const __m256i k__cospi_p12_m20 = PAIR256_SET_EPI16(cospi_12_64, -cospi_20_64);
  const __m256i k__cospi_m28_p04 = PAIR256_SET_EPI16(-cospi_28_64, cospi_4_64);
  const __m256i k__cospi_m12_p20 = PAIR256_SET_EPI16(-cospi_12_64, cospi_20_64);
  const __m256i k__cospi_p08_p24 = PAIR256_SET_EPI16(cospi_8_64, cospi_24_64);
  const __m256i k__cospi_p24_m08 = PAIR256_SET_EPI16(cospi_24_64, -cospi_8_64);
  const __m256i k__cospi_m24_p08 = PAIR256_SET_EPI16(-cospi_24_64, cospi_8_64);
  const __m256i k__cospi_m16_m16 = _mm256_set1_epi16(-cospi_16_64);
  const __m256i k__cospi_p16_p16 = _mm256_set1_epi16(cospi_16_64);
  const __m256i k__cospi_p16_m16 = PAIR256_SET_EPI16(cospi_16_64, -cospi_16_64);
  const __m256i k__cospi_m16_p16 = PAIR256_SET_EPI16(-cospi_16_64, cospi_16_64);
  const __m256i k__DCT_CONST_ROUNDING = _mm256_set1_epi32(DCT_CONST_ROUNDING);
  const __m256i kZero = _mm256_setzero_si256();
  int k;

  // stage 1
  for (k = 0; k < 8; ++k) {
    u[2 * k] = _mm256_unpacklo_epi16(in[15 - 2 * k], in[2 * k]);
    u[2 * k + 1] = _mm256_unpackhi_epi16(in[15 - 2 * k], in[2 * k]);
  }

  v[0] = _mm256_madd_epi16(u[0], k__cospi_p01_p31);
  v[1] = _mm256_madd_epi16(u[1], k__cospi_p01_p31);
  v[2] = _mm256_madd_epi16(u[0], k__cospi_p31_m01);
  v[3] = _mm256_madd_epi16(u[1], k__cospi_p31_m01);
  v[4] = _mm256_madd_epi16(u[2], k__cospi_p05_p27);
  v[5] = _mm256_madd_epi16(u[3], k__cospi_p05_p27);
  v[6] = _mm256_madd_epi16(u[2], k__cospi_p27_m05);
  v[7] = _mm256_madd_epi16(u[3], k__cospi_p27_m05);
  v[8] = _mm256_madd_epi16(u[4], k__cospi_p09_p23);
  v[9] = _mm256_madd_epi16(u[5], k__cospi_p09_p23);
  v[10] = _mm256_madd_epi16(u[4], k__cospi_p23_m09);
  v[11] = _mm256_madd_epi16(u[5], k__cospi_p23_m09);
  v[12] = _mm256_madd_epi16(u[6], k__cospi_p13_p19);
  v[13] = _mm256_madd_epi16(u[7], k__cospi_p13_p19);
  v[14] = _mm256_madd_epi16(u[6], k__cospi_p19_m13);
  v[15] = _mm256_madd_epi16(u[7], k__cospi_p19_m13);
  v[16] = _mm256_madd_epi16(u[8], k__cospi_p17_p15);
  v[17] = _mm256_madd_epi16(u[9], k__cospi_p17_p15);
  v[18] = _mm256_madd_epi16(u[8], k__cospi_p15_m17);
  v[19] = _mm256_madd_epi16(u[9], k__cospi_p15_m17);
  v[20] = _mm256_madd_epi16(u[10], k__cospi_p21_p11);
  v[21] = _mm256_madd_epi16(u[11], k__cospi_p21_p11);
  v[22] = _mm256_madd_epi16(u[10], k__cospi_p11_m21);
  v[23] = _mm256_madd_epi16(u[11], k__cospi_p11_m21);
  v[24] = _mm256_madd_epi16(u[12], k__cospi_p25_p07);
  v[25] = _mm256_madd_epi16(u[13], k__cospi_p25_p07);
  v[26] = _mm256_madd_epi16(u[12], k__cospi_p07_m25);
  v[27] = _mm256_madd_epi16(u[13], k__cospi_p07_m25);
  v[28] = _mm256_madd_epi16(u[14], k__cospi_p29_p03);
  v[29] = _mm256_madd_epi16(u[15], k__cospi_p29_p03);
  v[30] = _mm256_madd_epi16(u[14], k__cospi_p03_m29);
  v[31] = _mm256_madd_epi16(u[15], k__cospi_p03_m29);

  for (k = 0; k < 8; ++k) {
    const __m256i add0 = _mm256_add_epi32(v[2 * k], v[16 + 2 * k]);
    const __m256i add1 = _mm256_add_epi32(v[2 * k + 1], v[17 + 2 * k]);
    const __m256i sub0 = _mm256_sub_epi32(v[2 * k], v[16 + 2 * k]);
    const __m256i sub1 = _mm256_sub_epi32(v[2 * k + 1], v[17 + 2 * k]);
    s[k] = add_round_shift_pack_avx2(add0, add1, &k__DCT_CONST_ROUNDING);
    s[8 + k] = add_round_shift_pack_avx2(sub0, sub1, &k__DCT_CONST_ROUNDING);
  }

  // stage 2
  for (k = 0; k < 4; ++k) {
    u[2 * k] = _mm256_unpacklo_epi16(s[8 + 2 * k], s[9 + 2 * k]);
    u[2 * k + 1] = _mm256_unpackhi_epi16(s[8 + 2 * k], s[9 + 2 * k]);
  }

  v[0] = _mm256_madd_epi16(u[0], k__cospi_p04_p28);
  v[1] = _mm256_madd_epi16(u[1], k__cospi_p04_p28);
  v[2] = _mm256_madd_epi16(u[0], k__cospi_p28_m04);
  v[3] = _mm256_madd_epi16(u[1], k__cospi_p28_m04);
  v[4] = _mm256_madd_epi16(u[2], k__cospi_p20_p12);
  v[5] = _mm256_madd_epi16(u[3], k__cospi_p20_p12);
  v[6] = _mm256_madd_epi16(u[2], k__cospi_p12_m20);
  v[7] = _mm256_madd_epi16(u[3], k__cospi_p12_m20);
  v[8] = _mm256_madd_epi16(u[4], k__cospi_m28_p04);
  v[9] = _mm256_madd_epi16(u[5], k__cospi_m28_p04);
  v[10] = _mm256_madd_epi16(u[4], k__cospi_p04_p28);
  v[11] = _mm256_madd_epi16(u[5], k__cospi_p04_p28);
  v[12] = _mm256_madd_epi16(u[6], k__cospi_m12_p20);
  v[13] = _mm256_madd_epi16(u[7], k__cospi_m12_p20);
  v[14] = _mm256_madd_epi16(u[6], k__cospi_p20_p12);
  v[15] = _mm256_madd_epi16(u[7], k__cospi_p20_p12);

  for (k = 0; k < 4; ++k) {
    const __m256i add0 = _mm256_add_epi32(v[2 * k], v[8 + 2 * k]);
    const __m256i add1 = _mm256_add_epi32(v[2 * k + 1], v[9 + 2 * k]);
    const __m256i sub0 = _mm256_sub_epi32(v[2 * k], v[8 + 2 * k]);
    const __m256i sub1 = _mm256_sub_epi32(v[2 * k + 1], v[9 + 2 * k]);
    x[k] = _mm256_add_epi16(s[k], s[k + 4]);
    x[k + 4] = _mm256_sub_epi16(s[k], s[k + 4]);
    x[8 + k] = add_round_shift_pack_avx2(add0, add1, &k__DCT_CONST_ROUNDING);
    x[12 + k] = add_round_shift_pack_avx2(sub0, sub1, &k__DCT_CONST_ROUNDING);
  }

  // stage 3
  u[0] = _mm256_unpacklo_epi16(x[4], x[5]);
  u[1] = _mm256_unpackhi_epi16(x[4], x[5]);
  u[2] = _mm256_unpacklo_epi16(x[6], x[7]);
  u[3] = _mm256_unpackhi_epi16(x[6], x[7]);
  u[4] = _mm256_unpacklo_epi16(x[12], x[13]);
  u[5] = _mm256_unpackhi_epi16(x[12], x[13]);
  u[6] = _mm256_unpacklo_epi16(x[14], x[15]);
  u[7] = _mm256_unpackhi_epi16(x[14], x[15]);

  v[0] = _mm256_madd_epi16(u[0], k__cospi_p08_p24);
  v[1] = _mm256_madd_epi16(u[1], k__cospi_p08_p24);
  v[2] = _mm256_madd_epi16(u[0], k__cospi_p24_m08);
  v[3] = _mm256_madd_epi16(u[1], k__cospi_p24_m08);
  v[4] = _mm256_madd_epi16(u[2], k__cospi_m24_p08);
  v[5] = _mm256_madd_epi16(u[3], k__cospi_m24_p08);
  v[6] = _mm256_madd_epi16(u[2], k__cospi_p08_p24);
  v[7] = _mm256_madd_epi16(u[3], k__cospi_p08_p24);
  v[8] = _mm256_madd_epi16(u[4], k__cospi_p08_p24);
  v[9] = _mm256_madd_epi16(u[5], k__cospi_p08_p24);
  v[10] = _mm256_madd_epi16(u[4], k__cospi_p24_m08);
  v[11] = _mm256_madd_epi16(u[5], k__cospi_p24_m08);
  v[12] = _mm256_madd_epi16(u[6], k__cospi_m24_p08);
  v[13] = _mm256_madd_epi16(u[7], k__cospi_m24_p08);
  v[14] = _mm256_madd_epi16(u[6], k__cospi_p08_p24);
  v[15] = _mm256_madd_epi16(u[7], k__cospi_p08_p24);

  s[0] = _mm256_add_epi16(x[0], x[2]);
  s[1] = _mm256_add_epi16(x[1], x[3]);
  s[2] = _mm256_sub_epi16(x[0], x[2]);
  s[3] = _mm256_sub_epi16(x[1], x[3]);
  s[8] = _mm256_add_epi16(x[8], x[10]);
  s[9] = _mm256_add_epi16(x[9], x[11]);
  s[10] = _mm256_sub_epi16(x[8], x[10]);
  s[11] = _mm256_sub_epi16(x[9], x[11]);

  for (k = 0; k < 2; ++k) {
    const __m256i a0 = _mm256_add_epi32(v[2 * k], v[4 + 2 * k]);
    const __m256i a1 = _mm256_add_epi32(v[2 * k + 1], v[5 + 2 * k]);
    const __m256i b0 = _mm256_sub_epi32(v[2 * k], v[4 + 2 * k]);
    const __m256i b1 = _mm256_sub_epi32(v[2 * k + 1], v[5 + 2 * k]);
    const __m256i c0 = _mm256_add_epi32(v[8 + 2 * k], v[12 + 2 * k]);
    const __m256i c1 = _mm256_add_epi32(v[9 + 2 * k], v[13 + 2 * k]);
    const __m256i d0 = _mm256_sub_epi32(v[8 + 2 * k], v[12 + 2 * k]);
    const __m256i d1 = _mm256_sub_epi32(v[9 + 2 * k], v[13 + 2 * k]);
    s[4 + k] = add_round_shift_pack_avx2(a0, a1, &k__DCT_CONST_ROUNDING);
    s[6 + k] = add_round_shift_pack_avx2(b0, b1, &k__DCT_CONST_ROUNDING);
    s[12 + k] = add_round_shift_pack_avx2(c0, c1, &k__DCT_CONST_ROUNDING);
    s[14 + k] = add_round_shift_pack_avx2(d0, d1, &k__DCT_CONST_ROUNDING);
  }

  // stage 4
  u[0] = _mm256_unpacklo_epi16(s[2], s[3]);
  u[1] = _mm256_unpackhi_epi16(s[2], s[3]);
  u[2] = _mm256_unpacklo_epi16(s[6], s[7]);
  u[3] = _mm256_unpackhi_epi16(s[6], s[7]);
  u[4] = _mm256_unpacklo_epi16(s[10], s[11]);
  u[5] = _mm256_unpackhi_epi16(s[10], s[11]);
  u[6] = _mm256_unpacklo_epi16(s[14], s[15]);
  u[7] = _mm256_unpackhi_epi16(s[14], s[15]);

  in[0] = s[0];
  in[1] = _mm256_sub_epi16(kZero, s[8]);
  in[2] = s[12];
  in[3] = _mm256_sub_epi16(kZero, s[4]);
  in[4] = madd_round_shift_avx2(u[2], u[3], k__cospi_p16_p16,
                                &k__DCT_CONST_ROUNDING);
  in[5] = madd_round_shift_avx2(u[6], u[7], k__cospi_m16_m16,
                                &k__DCT_CONST_ROUNDING);
  in[6] = madd_round_shift_avx2(u[4], u[5], k__cospi_p16_p16,
                                &k__DCT_CONST_ROUNDING);
  in[7] = madd_round_shift_avx2(u[0], u[1], k__cospi_m16_m16,
                                &k__DCT_CONST_ROUNDING);
  in[8] = madd_round_shift_avx2(u[0], u[1], k__cospi_p16_m16,
                                &k__DCT_CONST_ROUNDING);
  in[9] = madd_round_shift_avx2(u[4], u[5], k__cospi_m16_p16,
                                &k__DCT_CONST_ROUNDING);
  in[10] = madd_round_shift_avx2(u[6], u[7], k__cospi_p16_m16,
                                 &k__DCT_CONST_ROUNDING);
  in[11] = madd_round_shift_avx2(u[2], u[3], k__cospi_m16_p16,
                                 &k__DCT_CONST_ROUNDING);
  in[12] = s[5];
  in[13] = _mm256_sub_epi16(kZero, s[13]);
  in[14] = s[9];
  in[15] = _mm256_sub_epi16(kZero, s[1]);
}

static VPX_FORCE_INLINE void fdct16_avx2(__m256i *in) {
  fdct16_16col_avx2(in);
  transpose_16bit_16x16_avx2(in);
}

static VPX_FORCE_INLINE void fadst16_avx2(__m256i *in) {
  fadst16_16col_avx2(in);
  transpose_16bit_16x16_avx2(in);
}

// Performs 1D 8-point FDCT on packed rows in[0..3] = { [r0|r1], [r2|r3],
// [r4|r5], [r6|r7] } and outputs out[0..3] = { [r0|r4], [r1|r5], [r2|r6],
// [r3|r7] }.
static INLINE void fdct8x8_1d_avx2(const __m256i *const in,
                                   __m256i *const out) {
  const __m256i k2Cospi16 = _mm256_set1_epi16((int16_t)(2 * cospi_16_64));
  const __m256i kCos0 =
      pack_pair2_epi16_avx2(cospi_16_64, cospi_16_64, cospi_24_64, cospi_8_64);
  const __m256i kCos1 = pack_pair2_epi16_avx2(cospi_16_64, -cospi_16_64,
                                              -cospi_8_64, cospi_24_64);
  const __m256i kCos2 =
      pack_pair2_epi16_avx2(cospi_28_64, cospi_4_64, cospi_12_64, cospi_20_64);
  const __m256i kCos3 = pack_pair2_epi16_avx2(-cospi_4_64, cospi_28_64,
                                              -cospi_20_64, cospi_12_64);
  const __m256i r76 = _mm256_permute4x64_epi64(in[3], 0x4E);
  const __m256i r32 = _mm256_permute4x64_epi64(in[1], 0x4E);
  const __m256i s01 = _mm256_add_epi16(in[0], r76);
  const __m256i s32 = _mm256_add_epi16(r32, in[2]);
  const __m256i s76 = _mm256_sub_epi16(in[0], r76);
  const __m256i s45 = _mm256_sub_epi16(r32, in[2]);
  const __m256i x01 = _mm256_add_epi16(s01, s32);
  const __m256i x32 = _mm256_sub_epi16(s01, s32);
  const __m256i a_e = _mm256_permute2x128_si256(x01, x32, 0x30);
  const __m256i b_e = _mm256_permute2x128_si256(x01, x32, 0x21);
  const __m256i t23_arg = _mm256_permute2x128_si256(
      _mm256_sub_epi16(s76, s45), _mm256_add_epi16(s76, s45), 0x31);
  const __m256i t23 = _mm256_mulhrs_epi16(t23_arg, k2Cospi16);
  const __m256i s47 = _mm256_permute2x128_si256(s45, s76, 0x20);
  const __m256i sum_o = _mm256_add_epi16(s47, t23);
  const __m256i sub_o = _mm256_sub_epi16(s47, t23);
  const __m256i a_o = _mm256_permute2x128_si256(sum_o, sub_o, 0x20);
  const __m256i b_o = _mm256_permute2x128_si256(sum_o, sub_o, 0x31);
  __m256i y02, y46, y15, y73;

  txfm_butterfly2_256(a_e, b_e, &kCos0, &kCos1, &y02, &y46);
  txfm_butterfly2_256(a_o, b_o, &kCos2, &kCos3, &y15, &y73);

  out[0] = _mm256_permute2x128_si256(y02, y46, 0x20);
  out[1] = y15;
  out[2] = _mm256_permute2x128_si256(y02, y46, 0x31);
  out[3] = _mm256_permute2x128_si256(y73, y73, 0x01);
}

void vp9_fht8x8_avx2(const int16_t *input, tran_low_t *output, int stride,
                     int tx_type) {
  __m256i in[4], p0[4], b[4], p1[4];
  int i;

  assert(input != NULL);
  assert(output != NULL);
  assert(stride >= 8);
  assert(tx_type >= DCT_DCT && tx_type <= ADST_ADST);

  if (tx_type == DCT_DCT) {
    vpx_fdct8x8_avx2(input, output, stride);
    return;
  }

  for (i = 0; i < 4; ++i) {
    in[i] = _mm256_slli_epi16(
        pack_m128i_avx2(
            _mm_loadu_si128((const __m128i *)(input + (2 * i + 0) * stride)),
            _mm_loadu_si128((const __m128i *)(input + (2 * i + 1) * stride))),
        2);
  }
  if (tx_type == ADST_DCT || tx_type == ADST_ADST) {
    adst8x8_1d_avx2(in, p0);
  } else {
    fdct8x8_1d_avx2(in, p0);
  }
  transpose_8x8_half_avx2(p0, b);
  for (i = 0; i < 4; ++i) in[i] = _mm256_permute4x64_epi64(b[i], 0xD8);

  if (tx_type == DCT_ADST || tx_type == ADST_ADST) {
    adst8x8_1d_avx2(in, p1);
  } else {
    fdct8x8_1d_avx2(in, p1);
  }
  transpose_8x8_half_avx2(p1, b);
  for (i = 0; i < 4; ++i) {
    const __m256i v = _mm256_permute4x64_epi64(b[i], 0xD8);
    const __m256i sign = _mm256_srai_epi16(v, 15);
    const __m256i res = _mm256_srai_epi16(_mm256_sub_epi16(v, sign), 1);
#if CONFIG_VP9_HIGHBITDEPTH
    _mm256_storeu_si256((__m256i *)(output + i * 16),
                        _mm256_cvtepi16_epi32(_mm256_castsi256_si128(res)));
    _mm256_storeu_si256(
        (__m256i *)(output + i * 16 + 8),
        _mm256_cvtepi16_epi32(_mm256_extracti128_si256(res, 1)));
#else
    _mm256_storeu_si256((__m256i *)(output + i * 16), res);
#endif
  }
}

// Prevent ThinLTO from inlining the 512-byte stack buffer and large 16x16
// transform body into RD callers.
VPX_NOINLINE void vp9_fht16x16_avx2(const int16_t *input, tran_low_t *output,
                                    int stride, int tx_type) {
  __m256i in[16];

  switch (tx_type) {
    case DCT_DCT: vpx_fdct16x16_avx2(input, output, stride); break;
    case ADST_DCT:
      load_buffer_16x16_avx2(input, in, stride);
      fadst16_avx2(in);
      right_shift_16x16_avx2(in);
      fdct16_avx2(in);
      write_buffer_16x16_avx2(output, in);
      break;
    case DCT_ADST:
      load_buffer_16x16_avx2(input, in, stride);
      fdct16_avx2(in);
      right_shift_16x16_avx2(in);
      fadst16_avx2(in);
      write_buffer_16x16_avx2(output, in);
      break;
    default:
      assert(tx_type == ADST_ADST);
      load_buffer_16x16_avx2(input, in, stride);
      fadst16_avx2(in);
      right_shift_16x16_avx2(in);
      fadst16_avx2(in);
      write_buffer_16x16_avx2(output, in);
      break;
  }
}

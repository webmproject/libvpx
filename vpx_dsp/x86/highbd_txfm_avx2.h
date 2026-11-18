/*
 *  Copyright (c) 2026 The WebM project authors. All Rights Reserved.
 *
 *  Use of this source code is governed by a BSD-style license
 *  that can be found in the LICENSE file in the root of the source
 *  tree. An additional intellectual property rights grant can be found
 *  in the file PATENTS.  All contributing project authors may
 *  be found in the AUTHORS file in the root of the source tree.
 */

#ifndef VPX_VPX_DSP_X86_HIGHBD_TXFM_AVX2_H_
#define VPX_VPX_DSP_X86_HIGHBD_TXFM_AVX2_H_

#include <immintrin.h>

#include "vpx_dsp/txfm_common.h"

// AVX2 lacks 64-bit arithmetic right shift (_mm256_srai_epi64).
// Multiplying by (c * 4) shifts the product left by 2, so adding
// (DCT_CONST_ROUNDING << 2) places the rounded >> 14 result in bits [16:47].
// Logical right shift by 16 places even lanes in [0:31]; left shift by 16
// places odd lanes in [32:63]; _mm256_blend_epi32(..., 0xAA) merges them.
static INLINE __m256i highbd_mul_round_shift_avx2(const __m256i a,
                                                  const tran_coef_t c) {
  const __m256i vc = _mm256_set1_epi32((int32_t)c * 4);
  const __m256i vrnd = _mm256_set1_epi64x((int64_t)DCT_CONST_ROUNDING << 2);
  const __m256i p_e = _mm256_add_epi64(_mm256_mul_epi32(a, vc), vrnd);
  const __m256i p_o =
      _mm256_add_epi64(_mm256_mul_epi32(_mm256_srli_epi64(a, 32), vc), vrnd);
  return _mm256_blend_epi32(_mm256_srli_epi64(p_e, 16),
                            _mm256_slli_epi64(p_o, 16), 0xAA);
}

// mode 0 (inverse): out0 = round(a*c0 - b*c1), out1 = round(a*c1 + b*c0)
// mode 1 (forward): out0 = round(a*c0 + b*c1), out1 = round(b*c0 - a*c1)
// mode 2 (reflect): out0 = round(a*c0 + b*c1), out1 = round(a*c1 - b*c0)
static INLINE void highbd_butterfly_core_avx2(const __m256i a, const __m256i b,
                                              const tran_coef_t c0,
                                              const tran_coef_t c1,
                                              const int mode,
                                              __m256i *const out0,
                                              __m256i *const out1) {
  const __m256i vc0 = _mm256_set1_epi32((int32_t)c0 * 4);
  const __m256i vc1 = _mm256_set1_epi32((int32_t)c1 * 4);
  const __m256i vrnd = _mm256_set1_epi64x((int64_t)DCT_CONST_ROUNDING << 2);
  const __m256i a_odd = _mm256_srli_epi64(a, 32);
  const __m256i b_odd = _mm256_srli_epi64(b, 32);

  const __m256i a0_e = _mm256_mul_epi32(a, vc0);
  const __m256i a1_e = _mm256_mul_epi32(a, vc1);
  const __m256i b0_e = _mm256_mul_epi32(b, vc0);
  const __m256i b1_e = _mm256_mul_epi32(b, vc1);

  const __m256i a0_o = _mm256_mul_epi32(a_odd, vc0);
  const __m256i a1_o = _mm256_mul_epi32(a_odd, vc1);
  const __m256i b0_o = _mm256_mul_epi32(b_odd, vc0);
  const __m256i b1_o = _mm256_mul_epi32(b_odd, vc1);

  const __m256i d0_e =
      (mode == 0) ? _mm256_sub_epi64(a0_e, b1_e) : _mm256_add_epi64(a0_e, b1_e);
  const __m256i d0_o =
      (mode == 0) ? _mm256_sub_epi64(a0_o, b1_o) : _mm256_add_epi64(a0_o, b1_o);
  const __m256i d1_e = (mode == 0)   ? _mm256_add_epi64(a1_e, b0_e)
                       : (mode == 1) ? _mm256_sub_epi64(b0_e, a1_e)
                                     : _mm256_sub_epi64(a1_e, b0_e);
  const __m256i d1_o = (mode == 0)   ? _mm256_add_epi64(a1_o, b0_o)
                       : (mode == 1) ? _mm256_sub_epi64(b0_o, a1_o)
                                     : _mm256_sub_epi64(a1_o, b0_o);
  *out0 = _mm256_blend_epi32(
      _mm256_srli_epi64(_mm256_add_epi64(d0_e, vrnd), 16),
      _mm256_slli_epi64(_mm256_add_epi64(d0_o, vrnd), 16), 0xAA);
  *out1 = _mm256_blend_epi32(
      _mm256_srli_epi64(_mm256_add_epi64(d1_e, vrnd), 16),
      _mm256_slli_epi64(_mm256_add_epi64(d1_o, vrnd), 16), 0xAA);
}

static INLINE void highbd_butterfly_avx2(const __m256i in0, const __m256i in1,
                                         const tran_coef_t c0,
                                         const tran_coef_t c1,
                                         __m256i *const out0,
                                         __m256i *const out1) {
  highbd_butterfly_core_avx2(in0, in1, c0, c1, 0, out0, out1);
}

static INLINE void highbd_fwd_butterfly_avx2(const __m256i a, const __m256i b,
                                             const tran_coef_t c0,
                                             const tran_coef_t c1,
                                             __m256i *const out0,
                                             __m256i *const out1) {
  highbd_butterfly_core_avx2(a, b, c0, c1, 1, out0, out1);
}

static INLINE void highbd_fwd_butterfly_reflect_avx2(
    const __m256i a, const __m256i b, const tran_coef_t c0,
    const tran_coef_t c1, __m256i *const out0, __m256i *const out1) {
  highbd_butterfly_core_avx2(a, b, c0, c1, 2, out0, out1);
}

static INLINE void transpose_32bit_8x8_avx2(const __m256i *const in,
                                            __m256i *const out) {
  const __m256i t0 = _mm256_unpacklo_epi32(in[0], in[1]);
  const __m256i t1 = _mm256_unpackhi_epi32(in[0], in[1]);
  const __m256i t2 = _mm256_unpacklo_epi32(in[2], in[3]);
  const __m256i t3 = _mm256_unpackhi_epi32(in[2], in[3]);
  const __m256i t4 = _mm256_unpacklo_epi32(in[4], in[5]);
  const __m256i t5 = _mm256_unpackhi_epi32(in[4], in[5]);
  const __m256i t6 = _mm256_unpacklo_epi32(in[6], in[7]);
  const __m256i t7 = _mm256_unpackhi_epi32(in[6], in[7]);

  const __m256i u0 = _mm256_unpacklo_epi64(t0, t2);
  const __m256i u1 = _mm256_unpackhi_epi64(t0, t2);
  const __m256i u2 = _mm256_unpacklo_epi64(t1, t3);
  const __m256i u3 = _mm256_unpackhi_epi64(t1, t3);
  const __m256i u4 = _mm256_unpacklo_epi64(t4, t6);
  const __m256i u5 = _mm256_unpackhi_epi64(t4, t6);
  const __m256i u6 = _mm256_unpacklo_epi64(t5, t7);
  const __m256i u7 = _mm256_unpackhi_epi64(t5, t7);

  out[0] = _mm256_permute2x128_si256(u0, u4, 0x20);
  out[1] = _mm256_permute2x128_si256(u1, u5, 0x20);
  out[2] = _mm256_permute2x128_si256(u2, u6, 0x20);
  out[3] = _mm256_permute2x128_si256(u3, u7, 0x20);
  out[4] = _mm256_permute2x128_si256(u0, u4, 0x31);
  out[5] = _mm256_permute2x128_si256(u1, u5, 0x31);
  out[6] = _mm256_permute2x128_si256(u2, u6, 0x31);
  out[7] = _mm256_permute2x128_si256(u3, u7, 0x31);
}

static INLINE void recon_and_store_8_avx2(const __m256i v, uint16_t *const dst,
                                          const __m256i *const vrnd,
                                          const int shift,
                                          const __m128i *const vmax) {
  const __m256i d =
      _mm256_cvtepu16_epi32(_mm_loadu_si128((const __m128i *)dst));
  const __m256i res = _mm256_srai_epi32(_mm256_add_epi32(v, *vrnd), shift);
  const __m256i sum = _mm256_add_epi32(d, res);
  const __m128i lo = _mm256_castsi256_si128(sum);
  const __m128i hi = _mm256_extracti128_si256(sum, 1);
  const __m128i packed = _mm_min_epu16(_mm_packus_epi32(lo, hi), *vmax);
  _mm_storeu_si128((__m128i *)dst, packed);
}

static INLINE void highbd_idct8_8col_avx2(__m256i *const io) {
  __m256i s0, s1, s2, s3, s5, s6;
  __m256i t4, t5, t6, t7;

  highbd_butterfly_avx2(io[1], io[7], cospi_28_64, cospi_4_64, &t4, &t7);
  highbd_butterfly_avx2(io[5], io[3], cospi_12_64, cospi_20_64, &t5, &t6);
  highbd_butterfly_avx2(io[0], io[4], cospi_16_64, cospi_16_64, &s1, &s0);
  highbd_butterfly_avx2(io[2], io[6], cospi_24_64, cospi_8_64, &s2, &s3);

  {
    const __m256i e0 = _mm256_add_epi32(s0, s3);
    const __m256i e1 = _mm256_add_epi32(s1, s2);
    const __m256i e2 = _mm256_sub_epi32(s1, s2);
    const __m256i e3 = _mm256_sub_epi32(s0, s3);
    const __m256i u4 = _mm256_add_epi32(t4, t5);
    const __m256i u5 = _mm256_sub_epi32(t4, t5);
    const __m256i u6 = _mm256_sub_epi32(t7, t6);
    const __m256i u7 = _mm256_add_epi32(t6, t7);
    highbd_butterfly_avx2(u6, u5, cospi_16_64, cospi_16_64, &s5, &s6);

    io[0] = _mm256_add_epi32(e0, u7);
    io[7] = _mm256_sub_epi32(e0, u7);
    io[1] = _mm256_add_epi32(e1, s6);
    io[6] = _mm256_sub_epi32(e1, s6);
    io[2] = _mm256_add_epi32(e2, s5);
    io[5] = _mm256_sub_epi32(e2, s5);
    io[3] = _mm256_add_epi32(e3, u4);
    io[4] = _mm256_sub_epi32(e3, u4);
  }
}

static INLINE void highbd_idct16_8col_avx2(const __m256i *const in,
                                           __m256i *const out) {
  __m256i s1[16], s2[16];
  int i;

  s1[0] = in[0];
  s1[1] = in[8];
  s1[2] = in[4];
  s1[3] = in[12];
  s1[4] = in[2];
  s1[5] = in[10];
  s1[6] = in[6];
  s1[7] = in[14];
  s1[8] = in[1];
  s1[9] = in[9];
  s1[10] = in[5];
  s1[11] = in[13];
  s1[12] = in[3];
  s1[13] = in[11];
  s1[14] = in[7];
  s1[15] = in[15];

  for (i = 0; i < 8; ++i) s2[i] = s1[i];
  highbd_butterfly_avx2(s1[8], s1[15], cospi_30_64, cospi_2_64, &s2[8],
                        &s2[15]);
  highbd_butterfly_avx2(s1[9], s1[14], cospi_14_64, cospi_18_64, &s2[9],
                        &s2[14]);
  highbd_butterfly_avx2(s1[10], s1[13], cospi_22_64, cospi_10_64, &s2[10],
                        &s2[13]);
  highbd_butterfly_avx2(s1[11], s1[12], cospi_6_64, cospi_26_64, &s2[11],
                        &s2[12]);

  for (i = 0; i < 4; ++i) s1[i] = s2[i];
  highbd_butterfly_avx2(s2[4], s2[7], cospi_28_64, cospi_4_64, &s1[4], &s1[7]);
  highbd_butterfly_avx2(s2[5], s2[6], cospi_12_64, cospi_20_64, &s1[5], &s1[6]);
  s1[8] = _mm256_add_epi32(s2[8], s2[9]);
  s1[9] = _mm256_sub_epi32(s2[8], s2[9]);
  s1[10] = _mm256_sub_epi32(s2[11], s2[10]);
  s1[11] = _mm256_add_epi32(s2[10], s2[11]);
  s1[12] = _mm256_add_epi32(s2[12], s2[13]);
  s1[13] = _mm256_sub_epi32(s2[12], s2[13]);
  s1[14] = _mm256_sub_epi32(s2[15], s2[14]);
  s1[15] = _mm256_add_epi32(s2[14], s2[15]);

  highbd_butterfly_avx2(s1[0], s1[1], cospi_16_64, cospi_16_64, &s2[1], &s2[0]);
  highbd_butterfly_avx2(s1[2], s1[3], cospi_24_64, cospi_8_64, &s2[2], &s2[3]);
  s2[4] = _mm256_add_epi32(s1[4], s1[5]);
  s2[5] = _mm256_sub_epi32(s1[4], s1[5]);
  s2[6] = _mm256_sub_epi32(s1[7], s1[6]);
  s2[7] = _mm256_add_epi32(s1[6], s1[7]);
  s2[8] = s1[8];
  s2[15] = s1[15];
  highbd_butterfly_avx2(s1[14], s1[9], cospi_24_64, cospi_8_64, &s2[9],
                        &s2[14]);
  highbd_butterfly_avx2(s1[13], s1[10], -cospi_8_64, cospi_24_64, &s2[10],
                        &s2[13]);
  s2[11] = s1[11];
  s2[12] = s1[12];

  s1[0] = _mm256_add_epi32(s2[0], s2[3]);
  s1[1] = _mm256_add_epi32(s2[1], s2[2]);
  s1[2] = _mm256_sub_epi32(s2[1], s2[2]);
  s1[3] = _mm256_sub_epi32(s2[0], s2[3]);
  s1[4] = s2[4];
  highbd_butterfly_avx2(s2[6], s2[5], cospi_16_64, cospi_16_64, &s1[5], &s1[6]);
  s1[7] = s2[7];
  s1[8] = _mm256_add_epi32(s2[8], s2[11]);
  s1[9] = _mm256_add_epi32(s2[9], s2[10]);
  s1[10] = _mm256_sub_epi32(s2[9], s2[10]);
  s1[11] = _mm256_sub_epi32(s2[8], s2[11]);
  s1[12] = _mm256_sub_epi32(s2[15], s2[12]);
  s1[13] = _mm256_sub_epi32(s2[14], s2[13]);
  s1[14] = _mm256_add_epi32(s2[13], s2[14]);
  s1[15] = _mm256_add_epi32(s2[12], s2[15]);

  s2[0] = _mm256_add_epi32(s1[0], s1[7]);
  s2[1] = _mm256_add_epi32(s1[1], s1[6]);
  s2[2] = _mm256_add_epi32(s1[2], s1[5]);
  s2[3] = _mm256_add_epi32(s1[3], s1[4]);
  s2[4] = _mm256_sub_epi32(s1[3], s1[4]);
  s2[5] = _mm256_sub_epi32(s1[2], s1[5]);
  s2[6] = _mm256_sub_epi32(s1[1], s1[6]);
  s2[7] = _mm256_sub_epi32(s1[0], s1[7]);
  s2[8] = s1[8];
  s2[9] = s1[9];
  highbd_butterfly_avx2(s1[13], s1[10], cospi_16_64, cospi_16_64, &s2[10],
                        &s2[13]);
  highbd_butterfly_avx2(s1[12], s1[11], cospi_16_64, cospi_16_64, &s2[11],
                        &s2[12]);
  s2[14] = s1[14];
  s2[15] = s1[15];

  for (i = 0; i < 8; ++i) {
    out[i] = _mm256_add_epi32(s2[i], s2[15 - i]);
    out[15 - i] = _mm256_sub_epi32(s2[i], s2[15 - i]);
  }
}

#endif  // VPX_VPX_DSP_X86_HIGHBD_TXFM_AVX2_H_

/*
 *  Copyright (c) 2026 The WebM project authors. All Rights Reserved.
 *
 *  Use of this source code is governed by a BSD-style license
 *  that can be found in the LICENSE file in the root of the source
 *  tree. An additional intellectual property rights grant can be found
 *  in the file PATENTS.  All contributing project authors may
 *  be found in the AUTHORS file in the root of the source tree.
 */

#ifndef VPX_VPX_DSP_X86_TXFM_COMMON_AVX2_H_
#define VPX_VPX_DSP_X86_TXFM_COMMON_AVX2_H_

#include <immintrin.h>  // AVX2

#include "vpx_dsp/txfm_common.h"

static INLINE __m256i pair_set_epi16_avx2(int a, int b) {
  const uint32_t pair =
      ((uint32_t)(uint16_t)(int16_t)b << 16) | (uint16_t)(int16_t)a;
  return _mm256_set1_epi32((int32_t)pair);
}

static INLINE __m256i pack_m128i_avx2(const __m128i lo, const __m128i hi) {
  return _mm256_inserti128_si256(_mm256_castsi128_si256(lo), hi, 1);
}

static INLINE __m256i pack_pair2_epi16_avx2(int16_t lo0, int16_t lo1,
                                            int16_t hi0, int16_t hi1) {
  return _mm256_setr_epi16(lo0, lo1, lo0, lo1, lo0, lo1, lo0, lo1, hi0, hi1,
                           hi0, hi1, hi0, hi1, hi0, hi1);
}

static INLINE void transpose_8x8_half_avx2(const __m256i *const in,
                                           __m256i *const b) {
  const __m256i a0 = _mm256_unpacklo_epi16(in[0], in[1]);
  const __m256i a1 = _mm256_unpackhi_epi16(in[0], in[1]);
  const __m256i a2 = _mm256_unpacklo_epi16(in[2], in[3]);
  const __m256i a3 = _mm256_unpackhi_epi16(in[2], in[3]);
  b[0] = _mm256_unpacklo_epi32(a0, a2);
  b[1] = _mm256_unpackhi_epi32(a0, a2);
  b[2] = _mm256_unpacklo_epi32(a1, a3);
  b[3] = _mm256_unpackhi_epi32(a1, a3);
}

static INLINE void txfm_butterfly2_256(const __m256i a, const __m256i b,
                                       const __m256i *const c0,
                                       const __m256i *const c1,
                                       __m256i *const out0,
                                       __m256i *const out1) {
  const __m256i rnd = _mm256_set1_epi32(DCT_CONST_ROUNDING);
  const __m256i lo = _mm256_unpacklo_epi16(a, b);
  const __m256i hi = _mm256_unpackhi_epi16(a, b);
  const __m256i p0_lo = _mm256_srai_epi32(
      _mm256_add_epi32(_mm256_madd_epi16(lo, *c0), rnd), DCT_CONST_BITS);
  const __m256i p0_hi = _mm256_srai_epi32(
      _mm256_add_epi32(_mm256_madd_epi16(hi, *c0), rnd), DCT_CONST_BITS);
  const __m256i p1_lo = _mm256_srai_epi32(
      _mm256_add_epi32(_mm256_madd_epi16(lo, *c1), rnd), DCT_CONST_BITS);
  const __m256i p1_hi = _mm256_srai_epi32(
      _mm256_add_epi32(_mm256_madd_epi16(hi, *c1), rnd), DCT_CONST_BITS);
  *out0 = _mm256_packs_epi32(p0_lo, p0_hi);
  *out1 = _mm256_packs_epi32(p1_lo, p1_hi);
}

static INLINE void txfm_adst_pair_round2_256(
    const __m256i *const in0, const __m256i *const in1,
    const __m256i *const in2, const __m256i *const in3,
    const __m256i *const c01, const __m256i *const c23, __m256i *const out_add,
    __m256i *const out_sub) {
  const __m256i rnd = _mm256_set1_epi32(DCT_CONST_ROUNDING);
  const __m256i a_lo =
      _mm256_madd_epi16(_mm256_unpacklo_epi16(*in0, *in1), *c01);
  const __m256i a_hi =
      _mm256_madd_epi16(_mm256_unpackhi_epi16(*in0, *in1), *c01);
  const __m256i b_lo =
      _mm256_madd_epi16(_mm256_unpacklo_epi16(*in2, *in3), *c23);
  const __m256i b_hi =
      _mm256_madd_epi16(_mm256_unpackhi_epi16(*in2, *in3), *c23);
  const __m256i a_lo_r = _mm256_add_epi32(a_lo, rnd);
  const __m256i a_hi_r = _mm256_add_epi32(a_hi, rnd);
  const __m256i s_lo =
      _mm256_srai_epi32(_mm256_add_epi32(a_lo_r, b_lo), DCT_CONST_BITS);
  const __m256i s_hi =
      _mm256_srai_epi32(_mm256_add_epi32(a_hi_r, b_hi), DCT_CONST_BITS);
  const __m256i d_lo =
      _mm256_srai_epi32(_mm256_sub_epi32(a_lo_r, b_lo), DCT_CONST_BITS);
  const __m256i d_hi =
      _mm256_srai_epi32(_mm256_sub_epi32(a_hi_r, b_hi), DCT_CONST_BITS);
  *out_add = _mm256_packs_epi32(s_lo, s_hi);
  *out_sub = _mm256_packs_epi32(d_lo, d_hi);
}

// Performs 1D 8-point ADST on packed rows in[0..3] = { [r0|r1], [r2|r3],
// [r4|r5], [r6|r7] } and outputs out[0..3] = { [r0|r4], [r1|r5], [r2|r6],
// [r3|r7] }.
static INLINE void adst8x8_1d_avx2(const __m256i *const in,
                                   __m256i *const out) {
  const __m256i zero = _mm256_setzero_si256();
  const __m256i s1_c01_a =
      pack_pair2_epi16_avx2(cospi_2_64, cospi_30_64, cospi_10_64, cospi_22_64);
  const __m256i s1_c23_a =
      pack_pair2_epi16_avx2(cospi_18_64, cospi_14_64, cospi_26_64, cospi_6_64);
  const __m256i s1_c01_b = pack_pair2_epi16_avx2(cospi_30_64, -cospi_2_64,
                                                 cospi_22_64, -cospi_10_64);
  const __m256i s1_c23_b = pack_pair2_epi16_avx2(cospi_14_64, -cospi_18_64,
                                                 cospi_6_64, -cospi_26_64);
  const __m256i s2_c01 =
      pack_pair2_epi16_avx2(cospi_8_64, cospi_24_64, cospi_24_64, -cospi_8_64);
  const __m256i s2_c23 =
      pack_pair2_epi16_avx2(-cospi_24_64, cospi_8_64, cospi_8_64, cospi_24_64);
  const __m256i s3_c0 =
      pack_pair2_epi16_avx2(cospi_16_64, cospi_16_64, cospi_16_64, cospi_16_64);
  const __m256i s3_c1 = pack_pair2_epi16_avx2(cospi_16_64, -cospi_16_64,
                                              cospi_16_64, -cospi_16_64);

  const __m256i x02 = _mm256_permute2x128_si256(in[3], in[2], 0x31);
  const __m256i x13 = _mm256_permute2x128_si256(in[0], in[1], 0x20);
  const __m256i x46 = _mm256_permute2x128_si256(in[1], in[0], 0x31);
  const __m256i x57 = _mm256_permute2x128_si256(in[2], in[3], 0x20);
  __m256i y02, y46, y13, y57, y01, y23, z01, z23;
  __m256i y44, y55, y66, y77, z45, z67, z26, z37, y26, y37;

  txfm_adst_pair_round2_256(&x02, &x13, &x46, &x57, &s1_c01_a, &s1_c23_a, &y02,
                            &y46);
  txfm_adst_pair_round2_256(&x02, &x13, &x46, &x57, &s1_c01_b, &s1_c23_b, &y13,
                            &y57);

  y01 = _mm256_permute2x128_si256(y02, y13, 0x20);
  y23 = _mm256_permute2x128_si256(y02, y13, 0x31);
  z01 = _mm256_add_epi16(y01, y23);
  z23 = _mm256_sub_epi16(y01, y23);

  y44 = _mm256_permute4x64_epi64(y46, 0x44);
  y55 = _mm256_permute4x64_epi64(y57, 0x44);
  y66 = _mm256_permute4x64_epi64(y46, 0xEE);
  y77 = _mm256_permute4x64_epi64(y57, 0xEE);
  txfm_adst_pair_round2_256(&y44, &y55, &y66, &y77, &s2_c01, &s2_c23, &z45,
                            &z67);

  z26 = _mm256_permute2x128_si256(z23, z67, 0x20);
  z37 = _mm256_permute2x128_si256(z23, z67, 0x31);
  txfm_butterfly2_256(z26, z37, &s3_c0, &s3_c1, &y26, &y37);

  out[0] = _mm256_permute2x128_si256(z01, y37, 0x20);
  out[1] = _mm256_sub_epi16(zero, _mm256_permute2x128_si256(z45, y37, 0x30));
  out[2] = _mm256_permute2x128_si256(y26, z45, 0x31);
  out[3] = _mm256_sub_epi16(zero, _mm256_permute2x128_si256(y26, z01, 0x30));
}

#endif  // VPX_VPX_DSP_X86_TXFM_COMMON_AVX2_H_

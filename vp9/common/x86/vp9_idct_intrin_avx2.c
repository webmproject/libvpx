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
#include "vp9/common/vp9_enums.h"
#include "vpx/vpx_integer.h"
#include "vpx_dsp/inv_txfm.h"
#include "vpx_ports/compiler_attributes.h"

#if !CONFIG_EMULATE_HARDWARE
#include "vpx_dsp/x86/txfm_common_avx2.h"
static INLINE __m256i pair_set_epi16_avx2(int a, int b) {
  const uint32_t pair =
      ((uint32_t)(uint16_t)(int16_t)b << 16) | (uint16_t)(int16_t)a;
  return _mm256_set1_epi32((int32_t)pair);
}

static INLINE __m256i idct_madd_round_shift_avx2(__m256i in, __m256i cospi) {
  const __m256i round = _mm256_set1_epi32(DCT_CONST_ROUNDING);
  return _mm256_srai_epi32(
      _mm256_add_epi32(_mm256_madd_epi16(in, cospi), round), DCT_CONST_BITS);
}

static INLINE void butterfly_avx2(__m256i in0, __m256i in1, int c0, int c1,
                                  __m256i *out0, __m256i *out1) {
  const __m256i cst0 = pair_set_epi16_avx2(c0, -c1);
  const __m256i cst1 = pair_set_epi16_avx2(c1, c0);
  const __m256i lo = _mm256_unpacklo_epi16(in0, in1);
  const __m256i hi = _mm256_unpackhi_epi16(in0, in1);
  *out0 = _mm256_packs_epi32(idct_madd_round_shift_avx2(lo, cst0),
                             idct_madd_round_shift_avx2(hi, cst0));
  *out1 = _mm256_packs_epi32(idct_madd_round_shift_avx2(lo, cst1),
                             idct_madd_round_shift_avx2(hi, cst1));
}

// Compute sum and difference of two weighted pairs before rounding/shifting:
//   sum  = dct_const_round_shift((a0 * ca0 + a1 * ca1) + (b0 * cb0 + b1 * cb1))
//   diff = dct_const_round_shift((a0 * ca0 + a1 * ca1) - (b0 * cb0 + b1 * cb1))
static INLINE void iadst16_dual_madd_avx2(const __m256i *a0, const __m256i *a1,
                                          int ca0, int ca1, const __m256i *b0,
                                          const __m256i *b1, int cb0, int cb1,
                                          __m256i *sum, __m256i *diff) {
  const __m256i round = _mm256_set1_epi32(DCT_CONST_ROUNDING);
  const __m256i csta = pair_set_epi16_avx2(ca0, ca1);
  const __m256i cstb = pair_set_epi16_avx2(cb0, cb1);
  const __m256i alo = _mm256_madd_epi16(_mm256_unpacklo_epi16(*a0, *a1), csta);
  const __m256i ahi = _mm256_madd_epi16(_mm256_unpackhi_epi16(*a0, *a1), csta);
  const __m256i blo = _mm256_madd_epi16(_mm256_unpacklo_epi16(*b0, *b1), cstb);
  const __m256i bhi = _mm256_madd_epi16(_mm256_unpackhi_epi16(*b0, *b1), cstb);
  const __m256i slo = _mm256_srai_epi32(
      _mm256_add_epi32(_mm256_add_epi32(alo, blo), round), DCT_CONST_BITS);
  const __m256i shi = _mm256_srai_epi32(
      _mm256_add_epi32(_mm256_add_epi32(ahi, bhi), round), DCT_CONST_BITS);
  const __m256i dlo = _mm256_srai_epi32(
      _mm256_add_epi32(_mm256_sub_epi32(alo, blo), round), DCT_CONST_BITS);
  const __m256i dhi = _mm256_srai_epi32(
      _mm256_add_epi32(_mm256_sub_epi32(ahi, bhi), round), DCT_CONST_BITS);
  *sum = _mm256_packs_epi32(slo, shi);
  *diff = _mm256_packs_epi32(dlo, dhi);
}

// Keep transpose non-inlined to share one copy across pass 1 and pass 2.
static VPX_NOINLINE void transpose_16bit_16x16_avx2(__m256i *io) {
  __m256i t[16], u[16];
  int i;
  for (i = 0; i < 8; ++i) {
    t[2 * i] = _mm256_unpacklo_epi16(io[2 * i], io[2 * i + 1]);
    t[2 * i + 1] = _mm256_unpackhi_epi16(io[2 * i], io[2 * i + 1]);
  }
  for (i = 0; i < 4; ++i) {
    u[4 * i] = _mm256_unpacklo_epi32(t[4 * i], t[4 * i + 2]);
    u[4 * i + 1] = _mm256_unpackhi_epi32(t[4 * i], t[4 * i + 2]);
    u[4 * i + 2] = _mm256_unpacklo_epi32(t[4 * i + 1], t[4 * i + 3]);
    u[4 * i + 3] = _mm256_unpackhi_epi32(t[4 * i + 1], t[4 * i + 3]);
  }
  for (i = 0; i < 2; ++i) {
    const int b = 8 * i;
    t[b + 0] = _mm256_unpacklo_epi64(u[b + 0], u[b + 4]);
    t[b + 1] = _mm256_unpackhi_epi64(u[b + 0], u[b + 4]);
    t[b + 2] = _mm256_unpacklo_epi64(u[b + 1], u[b + 5]);
    t[b + 3] = _mm256_unpackhi_epi64(u[b + 1], u[b + 5]);
    t[b + 4] = _mm256_unpacklo_epi64(u[b + 2], u[b + 6]);
    t[b + 5] = _mm256_unpackhi_epi64(u[b + 2], u[b + 6]);
    t[b + 6] = _mm256_unpacklo_epi64(u[b + 3], u[b + 7]);
    t[b + 7] = _mm256_unpackhi_epi64(u[b + 3], u[b + 7]);
  }
  for (i = 0; i < 8; ++i) {
    io[i] = _mm256_permute2x128_si256(t[i], t[i + 8], 0x20);
    io[i + 8] = _mm256_permute2x128_si256(t[i], t[i + 8], 0x31);
  }
}

// Keep 1D transforms non-inlined so ADST_DCT/DCT_ADST/ADST_ADST share code.
static VPX_NOINLINE void idct16_16col_avx2(__m256i *io) {
  __m256i step1[16], step2[16];

  // stage 1
  step1[0] = io[0];
  step1[1] = io[8];
  step1[2] = io[4];
  step1[3] = io[12];
  step1[4] = io[2];
  step1[5] = io[10];
  step1[6] = io[6];
  step1[7] = io[14];
  step1[8] = io[1];
  step1[9] = io[9];
  step1[10] = io[5];
  step1[11] = io[13];
  step1[12] = io[3];
  step1[13] = io[11];
  step1[14] = io[7];
  step1[15] = io[15];

  // stage 2
  step2[0] = step1[0];
  step2[1] = step1[1];
  step2[2] = step1[2];
  step2[3] = step1[3];
  step2[4] = step1[4];
  step2[5] = step1[5];
  step2[6] = step1[6];
  step2[7] = step1[7];
  butterfly_avx2(step1[8], step1[15], cospi_30_64, cospi_2_64, &step2[8],
                 &step2[15]);
  butterfly_avx2(step1[9], step1[14], cospi_14_64, cospi_18_64, &step2[9],
                 &step2[14]);
  butterfly_avx2(step1[10], step1[13], cospi_22_64, cospi_10_64, &step2[10],
                 &step2[13]);
  butterfly_avx2(step1[11], step1[12], cospi_6_64, cospi_26_64, &step2[11],
                 &step2[12]);

  // stage 3
  step1[0] = step2[0];
  step1[1] = step2[1];
  step1[2] = step2[2];
  step1[3] = step2[3];
  butterfly_avx2(step2[4], step2[7], cospi_28_64, cospi_4_64, &step1[4],
                 &step1[7]);
  butterfly_avx2(step2[5], step2[6], cospi_12_64, cospi_20_64, &step1[5],
                 &step1[6]);
  step1[8] = _mm256_add_epi16(step2[8], step2[9]);
  step1[9] = _mm256_sub_epi16(step2[8], step2[9]);
  step1[10] = _mm256_sub_epi16(step2[11], step2[10]);
  step1[11] = _mm256_add_epi16(step2[10], step2[11]);
  step1[12] = _mm256_add_epi16(step2[12], step2[13]);
  step1[13] = _mm256_sub_epi16(step2[12], step2[13]);
  step1[14] = _mm256_sub_epi16(step2[15], step2[14]);
  step1[15] = _mm256_add_epi16(step2[14], step2[15]);

  // stage 4
  butterfly_avx2(step1[0], step1[1], cospi_16_64, cospi_16_64, &step2[1],
                 &step2[0]);
  butterfly_avx2(step1[2], step1[3], cospi_24_64, cospi_8_64, &step2[2],
                 &step2[3]);
  step2[4] = _mm256_add_epi16(step1[4], step1[5]);
  step2[5] = _mm256_sub_epi16(step1[4], step1[5]);
  step2[6] = _mm256_sub_epi16(step1[7], step1[6]);
  step2[7] = _mm256_add_epi16(step1[6], step1[7]);
  step2[8] = step1[8];
  step2[15] = step1[15];
  butterfly_avx2(step1[14], step1[9], cospi_24_64, cospi_8_64, &step2[9],
                 &step2[14]);
  butterfly_avx2(step1[13], step1[10], -cospi_8_64, cospi_24_64, &step2[10],
                 &step2[13]);
  step2[11] = step1[11];
  step2[12] = step1[12];

  // stage 5
  step1[0] = _mm256_add_epi16(step2[0], step2[3]);
  step1[1] = _mm256_add_epi16(step2[1], step2[2]);
  step1[2] = _mm256_sub_epi16(step2[1], step2[2]);
  step1[3] = _mm256_sub_epi16(step2[0], step2[3]);
  step1[4] = step2[4];
  butterfly_avx2(step2[6], step2[5], cospi_16_64, cospi_16_64, &step1[5],
                 &step1[6]);
  step1[7] = step2[7];
  step1[8] = _mm256_add_epi16(step2[8], step2[11]);
  step1[9] = _mm256_add_epi16(step2[9], step2[10]);
  step1[10] = _mm256_sub_epi16(step2[9], step2[10]);
  step1[11] = _mm256_sub_epi16(step2[8], step2[11]);
  step1[12] = _mm256_sub_epi16(step2[15], step2[12]);
  step1[13] = _mm256_sub_epi16(step2[14], step2[13]);
  step1[14] = _mm256_add_epi16(step2[13], step2[14]);
  step1[15] = _mm256_add_epi16(step2[12], step2[15]);

  // stage 6
  step2[0] = _mm256_add_epi16(step1[0], step1[7]);
  step2[1] = _mm256_add_epi16(step1[1], step1[6]);
  step2[2] = _mm256_add_epi16(step1[2], step1[5]);
  step2[3] = _mm256_add_epi16(step1[3], step1[4]);
  step2[4] = _mm256_sub_epi16(step1[3], step1[4]);
  step2[5] = _mm256_sub_epi16(step1[2], step1[5]);
  step2[6] = _mm256_sub_epi16(step1[1], step1[6]);
  step2[7] = _mm256_sub_epi16(step1[0], step1[7]);
  step2[8] = step1[8];
  step2[9] = step1[9];
  butterfly_avx2(step1[13], step1[10], cospi_16_64, cospi_16_64, &step2[10],
                 &step2[13]);
  butterfly_avx2(step1[12], step1[11], cospi_16_64, cospi_16_64, &step2[11],
                 &step2[12]);
  step2[14] = step1[14];
  step2[15] = step1[15];

  // stage 7
  io[0] = _mm256_add_epi16(step2[0], step2[15]);
  io[1] = _mm256_add_epi16(step2[1], step2[14]);
  io[2] = _mm256_add_epi16(step2[2], step2[13]);
  io[3] = _mm256_add_epi16(step2[3], step2[12]);
  io[4] = _mm256_add_epi16(step2[4], step2[11]);
  io[5] = _mm256_add_epi16(step2[5], step2[10]);
  io[6] = _mm256_add_epi16(step2[6], step2[9]);
  io[7] = _mm256_add_epi16(step2[7], step2[8]);
  io[8] = _mm256_sub_epi16(step2[7], step2[8]);
  io[9] = _mm256_sub_epi16(step2[6], step2[9]);
  io[10] = _mm256_sub_epi16(step2[5], step2[10]);
  io[11] = _mm256_sub_epi16(step2[4], step2[11]);
  io[12] = _mm256_sub_epi16(step2[3], step2[12]);
  io[13] = _mm256_sub_epi16(step2[2], step2[13]);
  io[14] = _mm256_sub_epi16(step2[1], step2[14]);
  io[15] = _mm256_sub_epi16(step2[0], step2[15]);
}

static VPX_NOINLINE void iadst16_16col_avx2(__m256i *io) {
  const __m256i zero = _mm256_setzero_si256();
  __m256i x[16], t[16];

  x[0] = io[15];
  x[1] = io[0];
  x[2] = io[13];
  x[3] = io[2];
  x[4] = io[11];
  x[5] = io[4];
  x[6] = io[9];
  x[7] = io[6];
  x[8] = io[7];
  x[9] = io[8];
  x[10] = io[5];
  x[11] = io[10];
  x[12] = io[3];
  x[13] = io[12];
  x[14] = io[1];
  x[15] = io[14];

  // stage 1
  iadst16_dual_madd_avx2(&x[0], &x[1], cospi_1_64, cospi_31_64, &x[8], &x[9],
                         cospi_17_64, cospi_15_64, &t[0], &t[8]);
  iadst16_dual_madd_avx2(&x[0], &x[1], cospi_31_64, -cospi_1_64, &x[8], &x[9],
                         cospi_15_64, -cospi_17_64, &t[1], &t[9]);
  iadst16_dual_madd_avx2(&x[2], &x[3], cospi_5_64, cospi_27_64, &x[10], &x[11],
                         cospi_21_64, cospi_11_64, &t[2], &t[10]);
  iadst16_dual_madd_avx2(&x[2], &x[3], cospi_27_64, -cospi_5_64, &x[10], &x[11],
                         cospi_11_64, -cospi_21_64, &t[3], &t[11]);
  iadst16_dual_madd_avx2(&x[4], &x[5], cospi_9_64, cospi_23_64, &x[12], &x[13],
                         cospi_25_64, cospi_7_64, &t[4], &t[12]);
  iadst16_dual_madd_avx2(&x[4], &x[5], cospi_23_64, -cospi_9_64, &x[12], &x[13],
                         cospi_7_64, -cospi_25_64, &t[5], &t[13]);
  iadst16_dual_madd_avx2(&x[6], &x[7], cospi_13_64, cospi_19_64, &x[14], &x[15],
                         cospi_29_64, cospi_3_64, &t[6], &t[14]);
  iadst16_dual_madd_avx2(&x[6], &x[7], cospi_19_64, -cospi_13_64, &x[14],
                         &x[15], cospi_3_64, -cospi_29_64, &t[7], &t[15]);

  // stage 2
  x[0] = _mm256_add_epi16(t[0], t[4]);
  x[1] = _mm256_add_epi16(t[1], t[5]);
  x[2] = _mm256_add_epi16(t[2], t[6]);
  x[3] = _mm256_add_epi16(t[3], t[7]);
  x[4] = _mm256_sub_epi16(t[0], t[4]);
  x[5] = _mm256_sub_epi16(t[1], t[5]);
  x[6] = _mm256_sub_epi16(t[2], t[6]);
  x[7] = _mm256_sub_epi16(t[3], t[7]);
  iadst16_dual_madd_avx2(&t[8], &t[9], cospi_4_64, cospi_28_64, &t[12], &t[13],
                         -cospi_28_64, cospi_4_64, &x[8], &x[12]);
  iadst16_dual_madd_avx2(&t[8], &t[9], cospi_28_64, -cospi_4_64, &t[12], &t[13],
                         cospi_4_64, cospi_28_64, &x[9], &x[13]);
  iadst16_dual_madd_avx2(&t[10], &t[11], cospi_20_64, cospi_12_64, &t[14],
                         &t[15], -cospi_12_64, cospi_20_64, &x[10], &x[14]);
  iadst16_dual_madd_avx2(&t[10], &t[11], cospi_12_64, -cospi_20_64, &t[14],
                         &t[15], cospi_20_64, cospi_12_64, &x[11], &x[15]);

  // stage 3
  t[0] = _mm256_add_epi16(x[0], x[2]);
  t[1] = _mm256_add_epi16(x[1], x[3]);
  t[2] = _mm256_sub_epi16(x[0], x[2]);
  t[3] = _mm256_sub_epi16(x[1], x[3]);
  iadst16_dual_madd_avx2(&x[4], &x[5], cospi_8_64, cospi_24_64, &x[6], &x[7],
                         -cospi_24_64, cospi_8_64, &t[4], &t[6]);
  iadst16_dual_madd_avx2(&x[4], &x[5], cospi_24_64, -cospi_8_64, &x[6], &x[7],
                         cospi_8_64, cospi_24_64, &t[5], &t[7]);
  t[8] = _mm256_add_epi16(x[8], x[10]);
  t[9] = _mm256_add_epi16(x[9], x[11]);
  t[10] = _mm256_sub_epi16(x[8], x[10]);
  t[11] = _mm256_sub_epi16(x[9], x[11]);
  iadst16_dual_madd_avx2(&x[12], &x[13], cospi_8_64, cospi_24_64, &x[14],
                         &x[15], -cospi_24_64, cospi_8_64, &t[12], &t[14]);
  iadst16_dual_madd_avx2(&x[12], &x[13], cospi_24_64, -cospi_8_64, &x[14],
                         &x[15], cospi_8_64, cospi_24_64, &t[13], &t[15]);

  // stage 4
  butterfly_avx2(t[2], t[3], -cospi_16_64, cospi_16_64, &x[2], &x[3]);
  butterfly_avx2(t[7], t[6], cospi_16_64, cospi_16_64, &x[7], &x[6]);
  butterfly_avx2(t[11], t[10], cospi_16_64, cospi_16_64, &x[11], &x[10]);
  butterfly_avx2(t[14], t[15], -cospi_16_64, cospi_16_64, &x[14], &x[15]);

  io[0] = t[0];
  io[1] = _mm256_sub_epi16(zero, t[8]);
  io[2] = t[12];
  io[3] = _mm256_sub_epi16(zero, t[4]);
  io[4] = x[6];
  io[5] = x[14];
  io[6] = x[10];
  io[7] = x[2];
  io[8] = x[3];
  io[9] = x[11];
  io[10] = x[15];
  io[11] = x[7];
  io[12] = t[5];
  io[13] = _mm256_sub_epi16(zero, t[13]);
  io[14] = t[9];
  io[15] = _mm256_sub_epi16(zero, t[1]);
}

void vp9_iht16x16_256_add_avx2(const tran_low_t *input, uint8_t *dest,
                               int stride, int tx_type) {
  __m256i io[16];
  int i;
  const __m256i k_round6 = _mm256_set1_epi16(1 << (15 - 6));

  assert(tx_type >= DCT_DCT && tx_type < TX_TYPES);

  for (i = 0; i < 16; ++i) {
    const tran_low_t *row = input + i * 16;
#if CONFIG_VP9_HIGHBITDEPTH
    const __m256i a = _mm256_loadu_si256((const __m256i *)row);
    const __m256i b = _mm256_loadu_si256((const __m256i *)(row + 8));
    io[i] = _mm256_permute4x64_epi64(_mm256_packs_epi32(a, b), 0xD8);
#else
    io[i] = _mm256_loadu_si256((const __m256i *)row);
#endif  // CONFIG_VP9_HIGHBITDEPTH
  }

  transpose_16bit_16x16_avx2(io);
  if (tx_type == DCT_ADST || tx_type == ADST_ADST) {
    iadst16_16col_avx2(io);
  } else {
    idct16_16col_avx2(io);
  }
  transpose_16bit_16x16_avx2(io);
  if (tx_type == ADST_DCT || tx_type == ADST_ADST) {
    iadst16_16col_avx2(io);
  } else {
    idct16_16col_avx2(io);
  }

  for (i = 0; i < 16; ++i) {
    uint8_t *dst_row = dest + i * stride;
    const __m256i shifted = _mm256_mulhrs_epi16(io[i], k_round6);
    const __m256i pred =
        _mm256_cvtepu8_epi16(_mm_loadu_si128((const __m128i *)dst_row));
    const __m256i sum = _mm256_add_epi16(pred, shifted);
    const __m128i packed = _mm_packus_epi16(_mm256_castsi256_si128(sum),
                                            _mm256_extracti128_si256(sum, 1));
    _mm_storeu_si128((__m128i *)dst_row, packed);
  }
}
static INLINE __m128i pair_set_epi16_128(tran_coef_t a, tran_coef_t b) {
  return _mm_setr_epi16((int16_t)a, (int16_t)b, (int16_t)a, (int16_t)b,
                        (int16_t)a, (int16_t)b, (int16_t)a, (int16_t)b);
}

static INLINE void txfm_butterfly_128(
    const __m128i a, const __m128i b, const tran_coef_t c00,
    const tran_coef_t c01, const tran_coef_t c10, const tran_coef_t c11,
    __m128i *const out0, __m128i *const out1) {
  const __m128i rnd = _mm_set1_epi32(DCT_CONST_ROUNDING);
  const __m128i vc0 = pair_set_epi16_128(c00, c01);
  const __m128i vc1 = pair_set_epi16_128(c10, c11);
  const __m128i lo = _mm_unpacklo_epi16(a, b);
  const __m128i hi = _mm_unpackhi_epi16(a, b);
  const __m128i p0_lo = _mm_srai_epi32(
      _mm_add_epi32(_mm_madd_epi16(lo, vc0), rnd), DCT_CONST_BITS);
  const __m128i p0_hi = _mm_srai_epi32(
      _mm_add_epi32(_mm_madd_epi16(hi, vc0), rnd), DCT_CONST_BITS);
  const __m128i p1_lo = _mm_srai_epi32(
      _mm_add_epi32(_mm_madd_epi16(lo, vc1), rnd), DCT_CONST_BITS);
  const __m128i p1_hi = _mm_srai_epi32(
      _mm_add_epi32(_mm_madd_epi16(hi, vc1), rnd), DCT_CONST_BITS);
  *out0 = _mm_packs_epi32(p0_lo, p0_hi);
  *out1 = _mm_packs_epi32(p1_lo, p1_hi);
}

static INLINE __m256i load_input_pair_avx2(const tran_low_t *const r0,
                                           const tran_low_t *const r1) {
#if CONFIG_VP9_HIGHBITDEPTH
  const __m256i lo = _mm256_loadu_si256((const __m256i *)r0);
  const __m256i hi = _mm256_loadu_si256((const __m256i *)r1);
  return _mm256_permute4x64_epi64(_mm256_packs_epi32(lo, hi), 0xD8);
#else
  return pack_m128i_avx2(_mm_loadu_si128((const __m128i *)r0),
                         _mm_loadu_si128((const __m128i *)r1));
#endif
}

// Performs 1D 8-point IDCT on packed rows in[0..3] = { [r0|r1], [r2|r3],
// [r4|r5], [r6|r7] } and outputs out[0..3] = { [r0|r4], [r1|r5], [r2|r6],
// [r3|r7] }.
static INLINE void idct8x8_1d_avx2(const __m256i *const in,
                                   __m256i *const out) {
  const __m256i oc0 = pack_pair2_epi16_avx2(cospi_28_64, -cospi_4_64,
                                            cospi_12_64, -cospi_20_64);
  const __m256i oc1 =
      pack_pair2_epi16_avx2(cospi_4_64, cospi_28_64, cospi_20_64, cospi_12_64);
  const __m256i ec0 = pack_pair2_epi16_avx2(cospi_16_64, -cospi_16_64,
                                            cospi_24_64, -cospi_8_64);
  const __m256i ec1 =
      pack_pair2_epi16_avx2(cospi_16_64, cospi_16_64, cospi_8_64, cospi_24_64);
  const __m256i r15 = _mm256_permute2x128_si256(in[0], in[2], 0x31);
  const __m256i r73 = _mm256_permute2x128_si256(in[3], in[1], 0x31);
  const __m256i r02 = _mm256_permute2x128_si256(in[0], in[1], 0x20);
  const __m256i r46 = _mm256_permute2x128_si256(in[2], in[3], 0x20);
  __m256i t45, t76, s12, s03, s01, s32, e01, e32, t47, t56, u47, u56;
  __m128i s5, s6;
  __m256i u7s6, u4s5, r01, r76, r32, r45;

  txfm_butterfly2_256(r15, r73, &oc0, &oc1, &t45, &t76);
  txfm_butterfly2_256(r02, r46, &ec0, &ec1, &s12, &s03);

  s01 = _mm256_permute2x128_si256(s03, s12, 0x20);
  s32 = _mm256_permute2x128_si256(s03, s12, 0x31);
  e01 = _mm256_add_epi16(s01, s32);
  e32 = _mm256_sub_epi16(s01, s32);

  t47 = _mm256_permute2x128_si256(t45, t76, 0x20);
  t56 = _mm256_permute2x128_si256(t45, t76, 0x31);
  u47 = _mm256_add_epi16(t47, t56);
  u56 = _mm256_sub_epi16(t47, t56);
  txfm_butterfly_128(_mm256_extracti128_si256(u56, 1),
                     _mm256_castsi256_si128(u56), cospi_16_64, -cospi_16_64,
                     cospi_16_64, cospi_16_64, &s5, &s6);

  u7s6 = pack_m128i_avx2(_mm256_extracti128_si256(u47, 1), s6);
  u4s5 = pack_m128i_avx2(_mm256_castsi256_si128(u47), s5);
  r01 = _mm256_add_epi16(e01, u7s6);
  r76 = _mm256_sub_epi16(e01, u7s6);
  r32 = _mm256_add_epi16(e32, u4s5);
  r45 = _mm256_sub_epi16(e32, u4s5);

  out[0] = _mm256_permute2x128_si256(r01, r45, 0x20);
  out[1] = _mm256_permute2x128_si256(r01, r45, 0x31);
  out[2] = _mm256_permute2x128_si256(r32, r76, 0x31);
  out[3] = _mm256_permute2x128_si256(r32, r76, 0x20);
}

void vp9_iht8x8_64_add_avx2(const tran_low_t *input, uint8_t *dest, int stride,
                            int tx_type) {
  __m256i in[4], p0[4], b[4], p1[4];
  const __m256i rnd = _mm256_set1_epi16(16);
  int i;

  assert(input != NULL);
  assert(dest != NULL);
  assert(stride >= 8);
  assert(tx_type >= DCT_DCT && tx_type <= ADST_ADST);

  in[0] = load_input_pair_avx2(input + 0 * 8, input + 4 * 8);
  in[1] = load_input_pair_avx2(input + 1 * 8, input + 5 * 8);
  in[2] = load_input_pair_avx2(input + 2 * 8, input + 6 * 8);
  in[3] = load_input_pair_avx2(input + 3 * 8, input + 7 * 8);

  transpose_8x8_half_avx2(in, b);
  for (i = 0; i < 4; ++i) in[i] = _mm256_permute4x64_epi64(b[i], 0xD8);

  if (tx_type == DCT_ADST || tx_type == ADST_ADST) {
    adst8x8_1d_avx2(in, p0);
  } else {
    idct8x8_1d_avx2(in, p0);
  }

  transpose_8x8_half_avx2(p0, b);
  for (i = 0; i < 4; ++i) in[i] = _mm256_permute4x64_epi64(b[i], 0xD8);

  if (tx_type == ADST_DCT || tx_type == ADST_ADST) {
    adst8x8_1d_avx2(in, p1);
  } else {
    idct8x8_1d_avx2(in, p1);
  }

  for (i = 0; i < 4; ++i) {
    const __m256i res = _mm256_srai_epi16(_mm256_adds_epi16(p1[i], rnd), 5);
    uint8_t *const d0 = dest + i * stride;
    uint8_t *const d1 = dest + (i + 4) * stride;
    const __m128i dst01 =
        _mm_unpacklo_epi64(_mm_loadl_epi64((const __m128i *)d0),
                           _mm_loadl_epi64((const __m128i *)d1));
    const __m256i sum = _mm256_add_epi16(_mm256_cvtepu8_epi16(dst01), res);
    const __m128i packed = _mm_packus_epi16(_mm256_castsi256_si128(sum),
                                            _mm256_extracti128_si256(sum, 1));
    _mm_storel_epi64((__m128i *)d0, packed);
    _mm_storel_epi64((__m128i *)d1, _mm_srli_si128(packed, 8));
  }
}
#endif  // !CONFIG_EMULATE_HARDWARE

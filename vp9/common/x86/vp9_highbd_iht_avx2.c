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
#include <immintrin.h>

#include "./vpx_config.h"
#include "./vp9_rtcd.h"
#include "vp9/common/vp9_idct.h"
#include "vpx_dsp/txfm_common.h"
#include "vpx_dsp/x86/highbd_txfm_avx2.h"
#include "vpx_ports/mem.h"

// out_add = round((in0 * c0 + in1 * c1) + (in2 * c2 + in3 * c3))
// out_sub = round((in0 * c0 + in1 * c1) - (in2 * c2 + in3 * c3))
static INLINE void highbd_iadst_pair_round_avx2(
    const __m256i *const in0, const __m256i *const in1,
    const __m256i *const in2, const __m256i *const in3, const tran_coef_t c0,
    const tran_coef_t c1, const tran_coef_t c2, const tran_coef_t c3,
    __m256i *const out_add, __m256i *const out_sub) {
  const __m256i vc0 = _mm256_set1_epi32((int32_t)c0 * 4);
  const __m256i vc1 = _mm256_set1_epi32((int32_t)c1 * 4);
  const __m256i vc2 = _mm256_set1_epi32((int32_t)c2 * 4);
  const __m256i vc3 = _mm256_set1_epi32((int32_t)c3 * 4);
  const __m256i vrnd = _mm256_set1_epi64x((int64_t)DCT_CONST_ROUNDING << 2);

  const __m256i a_e = _mm256_add_epi64(_mm256_mul_epi32(*in0, vc0),
                                       _mm256_mul_epi32(*in1, vc1));
  const __m256i a_o =
      _mm256_add_epi64(_mm256_mul_epi32(_mm256_srli_epi64(*in0, 32), vc0),
                       _mm256_mul_epi32(_mm256_srli_epi64(*in1, 32), vc1));
  const __m256i b_e = _mm256_add_epi64(_mm256_mul_epi32(*in2, vc2),
                                       _mm256_mul_epi32(*in3, vc3));
  const __m256i b_o =
      _mm256_add_epi64(_mm256_mul_epi32(_mm256_srli_epi64(*in2, 32), vc2),
                       _mm256_mul_epi32(_mm256_srli_epi64(*in3, 32), vc3));

  const __m256i s_e = _mm256_add_epi64(_mm256_add_epi64(a_e, b_e), vrnd);
  const __m256i s_o = _mm256_add_epi64(_mm256_add_epi64(a_o, b_o), vrnd);
  const __m256i d_e = _mm256_add_epi64(_mm256_sub_epi64(a_e, b_e), vrnd);
  const __m256i d_o = _mm256_add_epi64(_mm256_sub_epi64(a_o, b_o), vrnd);
  *out_add = _mm256_blend_epi32(_mm256_srli_epi64(s_e, 16),
                                _mm256_slli_epi64(s_o, 16), 0xAA);
  *out_sub = _mm256_blend_epi32(_mm256_srli_epi64(d_e, 16),
                                _mm256_slli_epi64(d_o, 16), 0xAA);
}

static INLINE void highbd_iadst8_8col_avx2(__m256i *const io) {
  const __m256i x0 = io[7], x1 = io[0], x2 = io[5], x3 = io[2];
  const __m256i x4 = io[3], x5 = io[4], x6 = io[1], x7 = io[6];
  const __m256i zero = _mm256_setzero_si256();
  __m256i y0, y1, y2, y3, y4, y5, y6, y7;
  __m256i z0, z1, z2, z3, z4, z5, z6, z7;

  highbd_iadst_pair_round_avx2(&x0, &x1, &x4, &x5, cospi_2_64, cospi_30_64,
                               cospi_18_64, cospi_14_64, &y0, &y4);
  highbd_iadst_pair_round_avx2(&x0, &x1, &x4, &x5, cospi_30_64, -cospi_2_64,
                               cospi_14_64, -cospi_18_64, &y1, &y5);
  highbd_iadst_pair_round_avx2(&x2, &x3, &x6, &x7, cospi_10_64, cospi_22_64,
                               cospi_26_64, cospi_6_64, &y2, &y6);
  highbd_iadst_pair_round_avx2(&x2, &x3, &x6, &x7, cospi_22_64, -cospi_10_64,
                               cospi_6_64, -cospi_26_64, &y3, &y7);

  z0 = _mm256_add_epi32(y0, y2);
  z1 = _mm256_add_epi32(y1, y3);
  z2 = _mm256_sub_epi32(y0, y2);
  z3 = _mm256_sub_epi32(y1, y3);
  highbd_iadst_pair_round_avx2(&y4, &y5, &y6, &y7, cospi_8_64, cospi_24_64,
                               -cospi_24_64, cospi_8_64, &z4, &z6);
  highbd_iadst_pair_round_avx2(&y4, &y5, &y6, &y7, cospi_24_64, -cospi_8_64,
                               cospi_8_64, cospi_24_64, &z5, &z7);

  y2 = highbd_mul_round_shift_avx2(_mm256_add_epi32(z2, z3), cospi_16_64);
  y3 = highbd_mul_round_shift_avx2(_mm256_sub_epi32(z2, z3), cospi_16_64);
  y6 = highbd_mul_round_shift_avx2(_mm256_add_epi32(z6, z7), cospi_16_64);
  y7 = highbd_mul_round_shift_avx2(_mm256_sub_epi32(z6, z7), cospi_16_64);

  io[0] = z0;
  io[1] = _mm256_sub_epi32(zero, z4);
  io[2] = y6;
  io[3] = _mm256_sub_epi32(zero, y2);
  io[4] = y3;
  io[5] = _mm256_sub_epi32(zero, y7);
  io[6] = z5;
  io[7] = _mm256_sub_epi32(zero, z1);
}

void vp9_highbd_iht8x8_64_add_avx2(const tran_low_t *input, uint16_t *dest,
                                   int stride, int tx_type, int bd) {
  __m256i io[8];
  const __m256i vrnd = _mm256_set1_epi32(16);
  __m128i vmax;
  int i;
  assert(input != NULL);
  assert(dest != NULL);
  assert(stride >= 8);
  assert(tx_type >= DCT_DCT && tx_type <= ADST_ADST);
  assert(bd == 8 || bd == 10 || bd == 12);

  if (bd == 8) {
#if HAVE_SSE4_1
    vp9_highbd_iht8x8_64_add_sse4_1(input, dest, stride, tx_type, bd);
#else
    vp9_highbd_iht8x8_64_add_c(input, dest, stride, tx_type, bd);
#endif
    return;
  }

  vmax = _mm_set1_epi16((int16_t)((1 << bd) - 1));

  for (i = 0; i < 8; ++i) {
    io[i] = _mm256_loadu_si256((const __m256i *)(input + i * 8));
  }
  transpose_32bit_8x8_avx2(io, io);
  if (tx_type == DCT_ADST || tx_type == ADST_ADST) {
    highbd_iadst8_8col_avx2(io);
  } else {
    highbd_idct8_8col_avx2(io);
  }
  transpose_32bit_8x8_avx2(io, io);
  if (tx_type == ADST_DCT || tx_type == ADST_ADST) {
    highbd_iadst8_8col_avx2(io);
  } else {
    highbd_idct8_8col_avx2(io);
  }
  for (i = 0; i < 8; ++i) {
    recon_and_store_8_avx2(io[i], dest + i * stride, &vrnd, 5, &vmax);
  }
}

static INLINE void highbd_iadst16_8col_avx2(__m256i *const io) {
  const __m256i zero = _mm256_setzero_si256();
  const __m256i x0 = io[15], x1 = io[0], x2 = io[13], x3 = io[2];
  const __m256i x4 = io[11], x5 = io[4], x6 = io[9], x7 = io[6];
  const __m256i x8 = io[7], x9 = io[8], x10 = io[5], x11 = io[10];
  const __m256i x12 = io[3], x13 = io[12], x14 = io[1], x15 = io[14];
  __m256i y[16], z[16];

  highbd_iadst_pair_round_avx2(&x0, &x1, &x8, &x9, cospi_1_64, cospi_31_64,
                               cospi_17_64, cospi_15_64, &y[0], &y[8]);
  highbd_iadst_pair_round_avx2(&x0, &x1, &x8, &x9, cospi_31_64, -cospi_1_64,
                               cospi_15_64, -cospi_17_64, &y[1], &y[9]);
  highbd_iadst_pair_round_avx2(&x2, &x3, &x10, &x11, cospi_5_64, cospi_27_64,
                               cospi_21_64, cospi_11_64, &y[2], &y[10]);
  highbd_iadst_pair_round_avx2(&x2, &x3, &x10, &x11, cospi_27_64, -cospi_5_64,
                               cospi_11_64, -cospi_21_64, &y[3], &y[11]);
  highbd_iadst_pair_round_avx2(&x4, &x5, &x12, &x13, cospi_9_64, cospi_23_64,
                               cospi_25_64, cospi_7_64, &y[4], &y[12]);
  highbd_iadst_pair_round_avx2(&x4, &x5, &x12, &x13, cospi_23_64, -cospi_9_64,
                               cospi_7_64, -cospi_25_64, &y[5], &y[13]);
  highbd_iadst_pair_round_avx2(&x6, &x7, &x14, &x15, cospi_13_64, cospi_19_64,
                               cospi_29_64, cospi_3_64, &y[6], &y[14]);
  highbd_iadst_pair_round_avx2(&x6, &x7, &x14, &x15, cospi_19_64, -cospi_13_64,
                               cospi_3_64, -cospi_29_64, &y[7], &y[15]);

  z[0] = _mm256_add_epi32(y[0], y[4]);
  z[1] = _mm256_add_epi32(y[1], y[5]);
  z[2] = _mm256_add_epi32(y[2], y[6]);
  z[3] = _mm256_add_epi32(y[3], y[7]);
  z[4] = _mm256_sub_epi32(y[0], y[4]);
  z[5] = _mm256_sub_epi32(y[1], y[5]);
  z[6] = _mm256_sub_epi32(y[2], y[6]);
  z[7] = _mm256_sub_epi32(y[3], y[7]);
  highbd_iadst_pair_round_avx2(&y[8], &y[9], &y[12], &y[13], cospi_4_64,
                               cospi_28_64, -cospi_28_64, cospi_4_64, &z[8],
                               &z[12]);
  highbd_iadst_pair_round_avx2(&y[8], &y[9], &y[12], &y[13], cospi_28_64,
                               -cospi_4_64, cospi_4_64, cospi_28_64, &z[9],
                               &z[13]);
  highbd_iadst_pair_round_avx2(&y[10], &y[11], &y[14], &y[15], cospi_20_64,
                               cospi_12_64, -cospi_12_64, cospi_20_64, &z[10],
                               &z[14]);
  highbd_iadst_pair_round_avx2(&y[10], &y[11], &y[14], &y[15], cospi_12_64,
                               -cospi_20_64, cospi_20_64, cospi_12_64, &z[11],
                               &z[15]);

  y[0] = _mm256_add_epi32(z[0], z[2]);
  y[1] = _mm256_add_epi32(z[1], z[3]);
  y[2] = _mm256_sub_epi32(z[0], z[2]);
  y[3] = _mm256_sub_epi32(z[1], z[3]);
  highbd_iadst_pair_round_avx2(&z[4], &z[5], &z[6], &z[7], cospi_8_64,
                               cospi_24_64, -cospi_24_64, cospi_8_64, &y[4],
                               &y[6]);
  highbd_iadst_pair_round_avx2(&z[4], &z[5], &z[6], &z[7], cospi_24_64,
                               -cospi_8_64, cospi_8_64, cospi_24_64, &y[5],
                               &y[7]);
  y[8] = _mm256_add_epi32(z[8], z[10]);
  y[9] = _mm256_add_epi32(z[9], z[11]);
  y[10] = _mm256_sub_epi32(z[8], z[10]);
  y[11] = _mm256_sub_epi32(z[9], z[11]);
  highbd_iadst_pair_round_avx2(&z[12], &z[13], &z[14], &z[15], cospi_8_64,
                               cospi_24_64, -cospi_24_64, cospi_8_64, &y[12],
                               &y[14]);
  highbd_iadst_pair_round_avx2(&z[12], &z[13], &z[14], &z[15], cospi_24_64,
                               -cospi_8_64, cospi_8_64, cospi_24_64, &y[13],
                               &y[15]);

  z[2] =
      highbd_mul_round_shift_avx2(_mm256_add_epi32(y[2], y[3]), -cospi_16_64);
  z[3] = highbd_mul_round_shift_avx2(_mm256_sub_epi32(y[2], y[3]), cospi_16_64);
  z[6] = highbd_mul_round_shift_avx2(_mm256_add_epi32(y[6], y[7]), cospi_16_64);
  z[7] = highbd_mul_round_shift_avx2(_mm256_sub_epi32(y[7], y[6]), cospi_16_64);
  z[10] =
      highbd_mul_round_shift_avx2(_mm256_add_epi32(y[10], y[11]), cospi_16_64);
  z[11] =
      highbd_mul_round_shift_avx2(_mm256_sub_epi32(y[11], y[10]), cospi_16_64);
  z[14] =
      highbd_mul_round_shift_avx2(_mm256_add_epi32(y[14], y[15]), -cospi_16_64);
  z[15] =
      highbd_mul_round_shift_avx2(_mm256_sub_epi32(y[14], y[15]), cospi_16_64);

  io[0] = y[0];
  io[1] = _mm256_sub_epi32(zero, y[8]);
  io[2] = y[12];
  io[3] = _mm256_sub_epi32(zero, y[4]);
  io[4] = z[6];
  io[5] = z[14];
  io[6] = z[10];
  io[7] = z[2];
  io[8] = z[3];
  io[9] = z[11];
  io[10] = z[15];
  io[11] = z[7];
  io[12] = y[5];
  io[13] = _mm256_sub_epi32(zero, y[13]);
  io[14] = y[9];
  io[15] = _mm256_sub_epi32(zero, y[1]);
}

void vp9_highbd_iht16x16_256_add_avx2(const tran_low_t *input, uint16_t *dest,
                                      int stride, int tx_type, int bd) {
  DECLARE_ALIGNED(32, int32_t, tmp[16 * 16]);
  const __m256i vrnd = _mm256_set1_epi32(32);
  __m128i vmax;
  int chunk, i;
  assert(input != NULL);
  assert(dest != NULL);
  assert(stride >= 16);
  assert(tx_type >= DCT_DCT && tx_type <= ADST_ADST);
  assert(bd == 8 || bd == 10 || bd == 12);
  assert(((uintptr_t)tmp & 0x1f) == 0);

  if (bd == 8) {
#if HAVE_SSE4_1
    vp9_highbd_iht16x16_256_add_sse4_1(input, dest, stride, tx_type, bd);
#else
    vp9_highbd_iht16x16_256_add_c(input, dest, stride, tx_type, bd);
#endif
    return;
  }

  vmax = _mm_set1_epi16((int16_t)((1 << bd) - 1));

  for (chunk = 0; chunk < 16; chunk += 8) {
    __m256i io[16];
    for (i = 0; i < 8; ++i) {
      io[i] = _mm256_loadu_si256((const __m256i *)(input + (chunk + i) * 16));
      io[8 + i] =
          _mm256_loadu_si256((const __m256i *)(input + (chunk + i) * 16 + 8));
    }
    transpose_32bit_8x8_avx2(&io[0], &io[0]);
    transpose_32bit_8x8_avx2(&io[8], &io[8]);
    if (tx_type == DCT_ADST || tx_type == ADST_ADST) {
      highbd_iadst16_8col_avx2(io);
    } else {
      highbd_idct16_8col_avx2(io, io);
    }
    transpose_32bit_8x8_avx2(&io[0], &io[0]);
    transpose_32bit_8x8_avx2(&io[8], &io[8]);
    for (i = 0; i < 8; ++i) {
      _mm256_store_si256((__m256i *)(tmp + (chunk + i) * 16), io[i]);
      _mm256_store_si256((__m256i *)(tmp + (chunk + i) * 16 + 8), io[8 + i]);
    }
  }

  for (chunk = 0; chunk < 16; chunk += 8) {
    __m256i io[16];
    for (i = 0; i < 16; ++i) {
      io[i] = _mm256_load_si256((const __m256i *)(tmp + i * 16 + chunk));
    }
    if (tx_type == ADST_DCT || tx_type == ADST_ADST) {
      highbd_iadst16_8col_avx2(io);
    } else {
      highbd_idct16_8col_avx2(io, io);
    }
    for (i = 0; i < 16; ++i) {
      recon_and_store_8_avx2(io[i], dest + i * stride + chunk, &vrnd, 6, &vmax);
    }
  }
}

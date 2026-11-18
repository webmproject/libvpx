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
#include "./vpx_dsp_rtcd.h"
#include "vpx_dsp/txfm_common.h"
#include "vpx_dsp/x86/highbd_txfm_avx2.h"
#include "vpx_ports/mem.h"

static INLINE void highbd_fdct8_1d_avx2(__m256i *const io, int pass) {
  __m256i s0 = _mm256_add_epi32(io[0], io[7]);
  __m256i s1 = _mm256_add_epi32(io[1], io[6]);
  __m256i s2 = _mm256_add_epi32(io[2], io[5]);
  __m256i s3 = _mm256_add_epi32(io[3], io[4]);
  __m256i s4 = _mm256_sub_epi32(io[3], io[4]);
  __m256i s5 = _mm256_sub_epi32(io[2], io[5]);
  __m256i s6 = _mm256_sub_epi32(io[1], io[6]);
  __m256i s7 = _mm256_sub_epi32(io[0], io[7]);
  __m256i x0, x1, x2, x3, t2, t3;

  if (pass == 0) {
    s0 = _mm256_slli_epi32(s0, 2);
    s1 = _mm256_slli_epi32(s1, 2);
    s2 = _mm256_slli_epi32(s2, 2);
    s3 = _mm256_slli_epi32(s3, 2);
    s4 = _mm256_slli_epi32(s4, 2);
    s5 = _mm256_slli_epi32(s5, 2);
    s6 = _mm256_slli_epi32(s6, 2);
    s7 = _mm256_slli_epi32(s7, 2);
  }

  x0 = _mm256_add_epi32(s0, s3);
  x1 = _mm256_add_epi32(s1, s2);
  x2 = _mm256_sub_epi32(s1, s2);
  x3 = _mm256_sub_epi32(s0, s3);

  io[0] = highbd_mul_round_shift_avx2(_mm256_add_epi32(x0, x1), cospi_16_64);
  io[4] = highbd_mul_round_shift_avx2(_mm256_sub_epi32(x0, x1), cospi_16_64);
  highbd_fwd_butterfly_avx2(x2, x3, cospi_24_64, cospi_8_64, &io[2], &io[6]);

  t2 = highbd_mul_round_shift_avx2(_mm256_sub_epi32(s6, s5), cospi_16_64);
  t3 = highbd_mul_round_shift_avx2(_mm256_add_epi32(s6, s5), cospi_16_64);

  x0 = _mm256_add_epi32(s4, t2);
  x1 = _mm256_sub_epi32(s4, t2);
  x2 = _mm256_sub_epi32(s7, t3);
  x3 = _mm256_add_epi32(s7, t3);

  highbd_fwd_butterfly_avx2(x0, x3, cospi_28_64, cospi_4_64, &io[1], &io[7]);
  highbd_fwd_butterfly_avx2(x1, x2, cospi_12_64, cospi_20_64, &io[5], &io[3]);
}

void vpx_highbd_fdct8x8_avx2(const int16_t *input, tran_low_t *output,
                             int stride) {
  __m256i io[8];
  int i;
  assert(input != NULL);
  assert(output != NULL);
  assert(stride >= 8);

  for (i = 0; i < 8; ++i) {
    io[i] = _mm256_cvtepi16_epi32(
        _mm_loadu_si128((const __m128i *)(input + i * stride)));
  }

  highbd_fdct8_1d_avx2(io, 0);
  transpose_32bit_8x8_avx2(io, io);
  highbd_fdct8_1d_avx2(io, 1);
  transpose_32bit_8x8_avx2(io, io);

  for (i = 0; i < 8; ++i) {
    const __m256i sign = _mm256_srai_epi32(io[i], 31);
    const __m256i res = _mm256_srai_epi32(_mm256_sub_epi32(io[i], sign), 1);
    _mm256_storeu_si256((__m256i *)(output + i * 8), res);
  }
}

static INLINE void highbd_fdct32_1d_avx2(const __m256i *const in,
                                         __m256i *const out) {
  __m256i step[32], buf[32];
  int i;

  for (i = 0; i < 16; ++i) {
    step[i] = _mm256_add_epi32(in[i], in[31 - i]);
    step[16 + i] = _mm256_sub_epi32(in[15 - i], in[16 + i]);
  }

  for (i = 0; i < 8; ++i) {
    buf[i] = _mm256_add_epi32(step[i], step[15 - i]);
    buf[8 + i] = _mm256_sub_epi32(step[7 - i], step[8 + i]);
  }
  for (i = 0; i < 4; ++i) {
    buf[16 + i] = step[16 + i];
    buf[20 + i] = highbd_mul_round_shift_avx2(
        _mm256_sub_epi32(step[27 - i], step[20 + i]), cospi_16_64);
    buf[24 + i] = highbd_mul_round_shift_avx2(
        _mm256_add_epi32(step[24 + i], step[23 - i]), cospi_16_64);
    buf[28 + i] = step[28 + i];
  }

  for (i = 0; i < 4; ++i) {
    step[i] = _mm256_add_epi32(buf[i], buf[7 - i]);
    step[4 + i] = _mm256_sub_epi32(buf[3 - i], buf[4 + i]);
  }
  step[8] = buf[8];
  step[9] = buf[9];
  step[10] = highbd_mul_round_shift_avx2(_mm256_sub_epi32(buf[13], buf[10]),
                                         cospi_16_64);
  step[11] = highbd_mul_round_shift_avx2(_mm256_sub_epi32(buf[12], buf[11]),
                                         cospi_16_64);
  step[12] = highbd_mul_round_shift_avx2(_mm256_add_epi32(buf[12], buf[11]),
                                         cospi_16_64);
  step[13] = highbd_mul_round_shift_avx2(_mm256_add_epi32(buf[13], buf[10]),
                                         cospi_16_64);
  step[14] = buf[14];
  step[15] = buf[15];
  for (i = 0; i < 4; ++i) {
    step[16 + i] = _mm256_add_epi32(buf[16 + i], buf[23 - i]);
    step[20 + i] = _mm256_sub_epi32(buf[19 - i], buf[20 + i]);
    step[24 + i] = _mm256_sub_epi32(buf[31 - i], buf[24 + i]);
    step[28 + i] = _mm256_add_epi32(buf[28 + i], buf[27 - i]);
  }

  buf[0] = _mm256_add_epi32(step[0], step[3]);
  buf[1] = _mm256_add_epi32(step[1], step[2]);
  buf[2] = _mm256_sub_epi32(step[1], step[2]);
  buf[3] = _mm256_sub_epi32(step[0], step[3]);
  buf[4] = step[4];
  buf[5] = highbd_mul_round_shift_avx2(_mm256_sub_epi32(step[6], step[5]),
                                       cospi_16_64);
  buf[6] = highbd_mul_round_shift_avx2(_mm256_add_epi32(step[6], step[5]),
                                       cospi_16_64);
  buf[7] = step[7];
  buf[8] = _mm256_add_epi32(step[8], step[11]);
  buf[9] = _mm256_add_epi32(step[9], step[10]);
  buf[10] = _mm256_sub_epi32(step[9], step[10]);
  buf[11] = _mm256_sub_epi32(step[8], step[11]);
  buf[12] = _mm256_sub_epi32(step[15], step[12]);
  buf[13] = _mm256_sub_epi32(step[14], step[13]);
  buf[14] = _mm256_add_epi32(step[14], step[13]);
  buf[15] = _mm256_add_epi32(step[15], step[12]);
  buf[16] = step[16];
  buf[17] = step[17];
  highbd_fwd_butterfly_avx2(step[29], step[18], cospi_24_64, -cospi_8_64,
                            &buf[18], &buf[29]);
  highbd_fwd_butterfly_avx2(step[28], step[19], cospi_24_64, -cospi_8_64,
                            &buf[19], &buf[28]);
  highbd_fwd_butterfly_reflect_avx2(step[27], step[20], cospi_24_64,
                                    -cospi_8_64, &buf[27], &buf[20]);
  highbd_fwd_butterfly_reflect_avx2(step[26], step[21], cospi_24_64,
                                    -cospi_8_64, &buf[26], &buf[21]);
  buf[22] = step[22];
  buf[23] = step[23];
  buf[24] = step[24];
  buf[25] = step[25];
  buf[30] = step[30];
  buf[31] = step[31];

  step[0] = highbd_mul_round_shift_avx2(_mm256_add_epi32(buf[0], buf[1]),
                                        cospi_16_64);
  step[1] = highbd_mul_round_shift_avx2(_mm256_sub_epi32(buf[0], buf[1]),
                                        cospi_16_64);
  highbd_fwd_butterfly_avx2(buf[2], buf[3], cospi_24_64, cospi_8_64, &step[2],
                            &step[3]);
  step[4] = _mm256_add_epi32(buf[4], buf[5]);
  step[5] = _mm256_sub_epi32(buf[4], buf[5]);
  step[6] = _mm256_sub_epi32(buf[7], buf[6]);
  step[7] = _mm256_add_epi32(buf[7], buf[6]);
  step[8] = buf[8];
  highbd_fwd_butterfly_avx2(buf[14], buf[9], cospi_24_64, -cospi_8_64, &step[9],
                            &step[14]);
  highbd_fwd_butterfly_reflect_avx2(buf[13], buf[10], cospi_24_64, -cospi_8_64,
                                    &step[13], &step[10]);
  step[11] = buf[11];
  step[12] = buf[12];
  step[15] = buf[15];
  for (i = 16; i < 32; i += 8) {
    step[i + 0] = _mm256_add_epi32(buf[i + 0], buf[i + 3]);
    step[i + 1] = _mm256_add_epi32(buf[i + 1], buf[i + 2]);
    step[i + 2] = _mm256_sub_epi32(buf[i + 1], buf[i + 2]);
    step[i + 3] = _mm256_sub_epi32(buf[i + 0], buf[i + 3]);
  }
  step[20] = _mm256_sub_epi32(buf[23], buf[20]);
  step[21] = _mm256_sub_epi32(buf[22], buf[21]);
  step[22] = _mm256_add_epi32(buf[22], buf[21]);
  step[23] = _mm256_add_epi32(buf[23], buf[20]);
  step[28] = _mm256_sub_epi32(buf[31], buf[28]);
  step[29] = _mm256_sub_epi32(buf[30], buf[29]);
  step[30] = _mm256_add_epi32(buf[30], buf[29]);
  step[31] = _mm256_add_epi32(buf[31], buf[28]);

  buf[0] = step[0];
  buf[1] = step[1];
  buf[2] = step[2];
  buf[3] = step[3];
  highbd_fwd_butterfly_avx2(step[4], step[7], cospi_28_64, cospi_4_64, &buf[4],
                            &buf[7]);
  highbd_fwd_butterfly_avx2(step[5], step[6], cospi_12_64, cospi_20_64, &buf[5],
                            &buf[6]);
  buf[8] = _mm256_add_epi32(step[8], step[9]);
  buf[9] = _mm256_sub_epi32(step[8], step[9]);
  buf[10] = _mm256_sub_epi32(step[11], step[10]);
  buf[11] = _mm256_add_epi32(step[11], step[10]);
  buf[12] = _mm256_add_epi32(step[12], step[13]);
  buf[13] = _mm256_sub_epi32(step[12], step[13]);
  buf[14] = _mm256_sub_epi32(step[15], step[14]);
  buf[15] = _mm256_add_epi32(step[15], step[14]);
  buf[16] = step[16];
  highbd_fwd_butterfly_avx2(step[30], step[17], cospi_28_64, -cospi_4_64,
                            &buf[17], &buf[30]);
  highbd_fwd_butterfly_reflect_avx2(step[29], step[18], cospi_28_64,
                                    -cospi_4_64, &buf[29], &buf[18]);
  buf[19] = step[19];
  buf[20] = step[20];
  highbd_fwd_butterfly_avx2(step[26], step[21], cospi_12_64, -cospi_20_64,
                            &buf[21], &buf[26]);
  highbd_fwd_butterfly_reflect_avx2(step[25], step[22], cospi_12_64,
                                    -cospi_20_64, &buf[25], &buf[22]);
  buf[23] = step[23];
  buf[24] = step[24];
  buf[27] = step[27];
  buf[28] = step[28];
  buf[31] = step[31];

  for (i = 0; i < 8; ++i) step[i] = buf[i];
  highbd_fwd_butterfly_avx2(buf[8], buf[15], cospi_30_64, cospi_2_64, &step[8],
                            &step[15]);
  highbd_fwd_butterfly_avx2(buf[9], buf[14], cospi_14_64, cospi_18_64, &step[9],
                            &step[14]);
  highbd_fwd_butterfly_avx2(buf[10], buf[13], cospi_22_64, cospi_10_64,
                            &step[10], &step[13]);
  highbd_fwd_butterfly_avx2(buf[11], buf[12], cospi_6_64, cospi_26_64,
                            &step[11], &step[12]);
  for (i = 16; i < 32; i += 4) {
    step[i + 0] = _mm256_add_epi32(buf[i + 0], buf[i + 1]);
    step[i + 1] = _mm256_sub_epi32(buf[i + 0], buf[i + 1]);
    step[i + 2] = _mm256_sub_epi32(buf[i + 3], buf[i + 2]);
    step[i + 3] = _mm256_add_epi32(buf[i + 3], buf[i + 2]);
  }

  out[0] = step[0];
  out[16] = step[1];
  out[8] = step[2];
  out[24] = step[3];
  out[4] = step[4];
  out[20] = step[5];
  out[12] = step[6];
  out[28] = step[7];
  out[2] = step[8];
  out[18] = step[9];
  out[10] = step[10];
  out[26] = step[11];
  out[6] = step[12];
  out[22] = step[13];
  out[14] = step[14];
  out[30] = step[15];

  highbd_fwd_butterfly_avx2(step[16], step[31], cospi_31_64, cospi_1_64,
                            &out[1], &out[31]);
  highbd_fwd_butterfly_avx2(step[17], step[30], cospi_15_64, cospi_17_64,
                            &out[17], &out[15]);
  highbd_fwd_butterfly_avx2(step[18], step[29], cospi_23_64, cospi_9_64,
                            &out[9], &out[23]);
  highbd_fwd_butterfly_avx2(step[19], step[28], cospi_7_64, cospi_25_64,
                            &out[25], &out[7]);
  highbd_fwd_butterfly_avx2(step[20], step[27], cospi_27_64, cospi_5_64,
                            &out[5], &out[27]);
  highbd_fwd_butterfly_avx2(step[21], step[26], cospi_11_64, cospi_21_64,
                            &out[21], &out[11]);
  highbd_fwd_butterfly_avx2(step[22], step[25], cospi_19_64, cospi_13_64,
                            &out[13], &out[19]);
  highbd_fwd_butterfly_avx2(step[23], step[24], cospi_3_64, cospi_29_64,
                            &out[29], &out[3]);
}

void vpx_highbd_fdct32x32_avx2(const int16_t *input, tran_low_t *output,
                               int stride) {
  DECLARE_ALIGNED(32, int32_t, intermediate[32 * 32]);
  const __m256i zero = _mm256_setzero_si256();
  const __m256i one = _mm256_set1_epi32(1);
  int pass, col;
  assert(input != NULL);
  assert(output != NULL);
  assert(stride >= 32);
  assert(((uintptr_t)intermediate & 0x1f) == 0);

  for (pass = 0; pass < 2; ++pass) {
    for (col = 0; col < 32; col += 8) {
      __m256i in[32], out[32], tr0[8], tr1[8], tr2[8], tr3[8];
      int j;

      if (pass == 0) {
        for (j = 0; j < 32; ++j) {
          in[j] = _mm256_slli_epi32(
              _mm256_cvtepi16_epi32(
                  _mm_loadu_si128((const __m128i *)(input + j * stride + col))),
              2);
        }
        highbd_fdct32_1d_avx2(in, out);
        for (j = 0; j < 32; ++j) {
          const __m256i gt0 = _mm256_cmpgt_epi32(out[j], zero);
          out[j] = _mm256_srai_epi32(
              _mm256_add_epi32(_mm256_sub_epi32(out[j], gt0), one), 2);
        }
      } else {
        for (j = 0; j < 32; ++j) {
          in[j] =
              _mm256_load_si256((const __m256i *)(intermediate + j * 32 + col));
        }
        highbd_fdct32_1d_avx2(in, out);
        for (j = 0; j < 32; ++j) {
          const __m256i lt0 = _mm256_cmpgt_epi32(zero, out[j]);
          out[j] = _mm256_srai_epi32(
              _mm256_add_epi32(_mm256_sub_epi32(out[j], lt0), one), 2);
        }
      }

      transpose_32bit_8x8_avx2(&out[0], tr0);
      transpose_32bit_8x8_avx2(&out[8], tr1);
      transpose_32bit_8x8_avx2(&out[16], tr2);
      transpose_32bit_8x8_avx2(&out[24], tr3);

      if (pass == 0) {
        for (j = 0; j < 8; ++j) {
          _mm256_store_si256((__m256i *)(intermediate + (col + j) * 32 + 0),
                             tr0[j]);
          _mm256_store_si256((__m256i *)(intermediate + (col + j) * 32 + 8),
                             tr1[j]);
          _mm256_store_si256((__m256i *)(intermediate + (col + j) * 32 + 16),
                             tr2[j]);
          _mm256_store_si256((__m256i *)(intermediate + (col + j) * 32 + 24),
                             tr3[j]);
        }
      } else {
        for (j = 0; j < 8; ++j) {
          _mm256_storeu_si256((__m256i *)(output + (col + j) * 32 + 0), tr0[j]);
          _mm256_storeu_si256((__m256i *)(output + (col + j) * 32 + 8), tr1[j]);
          _mm256_storeu_si256((__m256i *)(output + (col + j) * 32 + 16),
                              tr2[j]);
          _mm256_storeu_si256((__m256i *)(output + (col + j) * 32 + 24),
                              tr3[j]);
        }
      }
    }
  }
}

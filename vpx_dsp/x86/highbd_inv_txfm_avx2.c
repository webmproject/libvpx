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

void vpx_highbd_idct8x8_64_add_avx2(const tran_low_t *input, uint16_t *dest,
                                    int stride, int bd) {
  __m256i io[8];
  const __m256i vrnd = _mm256_set1_epi32(16);
  __m128i vmax;
  int i;
  assert(input != NULL);
  assert(dest != NULL);
  assert(stride >= 8);
  assert(bd == 8 || bd == 10 || bd == 12);

  if (bd == 8) {
#if HAVE_SSE4_1
    vpx_highbd_idct8x8_64_add_sse4_1(input, dest, stride, bd);
#else
    vpx_highbd_idct8x8_64_add_c(input, dest, stride, bd);
#endif
    return;
  }

  vmax = _mm_set1_epi16((int16_t)((1 << bd) - 1));

  for (i = 0; i < 8; ++i) {
    io[i] = _mm256_loadu_si256((const __m256i *)(input + i * 8));
  }
  transpose_32bit_8x8_avx2(io, io);
  highbd_idct8_8col_avx2(io);
  transpose_32bit_8x8_avx2(io, io);
  highbd_idct8_8col_avx2(io);

  for (i = 0; i < 8; ++i) {
    recon_and_store_8_avx2(io[i], dest + i * stride, &vrnd, 5, &vmax);
  }
}

// Sparse 8x8 IDCT when input[4..7][*] == 0 and input[*][4..7] == 0.
static INLINE void highbd_idct8_half_8col_avx2(const __m256i *const in,
                                               __m256i *const out) {
  __m256i s0, s2, s3, t4, t5, t6, t7, u4, u5, u6, u7, o5, o6;
  highbd_butterfly_avx2(in[1], _mm256_setzero_si256(), cospi_28_64, cospi_4_64,
                        &t4, &t7);
  highbd_butterfly_avx2(_mm256_setzero_si256(), in[3], cospi_12_64, cospi_20_64,
                        &t5, &t6);
  s0 = highbd_mul_round_shift_avx2(in[0], cospi_16_64);
  highbd_butterfly_avx2(in[2], _mm256_setzero_si256(), cospi_24_64, cospi_8_64,
                        &s2, &s3);

  {
    const __m256i e0 = _mm256_add_epi32(s0, s3);
    const __m256i e1 = _mm256_add_epi32(s0, s2);
    const __m256i e2 = _mm256_sub_epi32(s0, s2);
    const __m256i e3 = _mm256_sub_epi32(s0, s3);

    u4 = _mm256_add_epi32(t4, t5);
    u5 = _mm256_sub_epi32(t4, t5);
    u6 = _mm256_sub_epi32(t7, t6);
    u7 = _mm256_add_epi32(t6, t7);
    highbd_butterfly_avx2(u6, u5, cospi_16_64, cospi_16_64, &o5, &o6);

    out[0] = _mm256_add_epi32(e0, u7);
    out[7] = _mm256_sub_epi32(e0, u7);
    out[1] = _mm256_add_epi32(e1, o6);
    out[6] = _mm256_sub_epi32(e1, o6);
    out[2] = _mm256_add_epi32(e2, o5);
    out[5] = _mm256_sub_epi32(e2, o5);
    out[3] = _mm256_add_epi32(e3, u4);
    out[4] = _mm256_sub_epi32(e3, u4);
  }
}

void vpx_highbd_idct8x8_12_add_avx2(const tran_low_t *input, uint16_t *dest,
                                    int stride, int bd) {
  __m128i r[4], t[4], c_out[8];
  __m256i io[8];
  const __m256i zero = _mm256_setzero_si256();
  const __m256i vrnd = _mm256_set1_epi32(16);
  __m128i vmax;
  int i;
  assert(input != NULL);
  assert(dest != NULL);
  assert(stride >= 8);
  assert(bd == 8 || bd == 10 || bd == 12);

  if (bd == 8) {
#if HAVE_SSE4_1
    vpx_highbd_idct8x8_12_add_sse4_1(input, dest, stride, bd);
#else
    vpx_highbd_idct8x8_12_add_c(input, dest, stride, bd);
#endif
    return;
  }

  vmax = _mm_set1_epi16((int16_t)((1 << bd) - 1));

  // Pass 1: top-left 4x4 -> 4 rows x 8 cols.
  for (i = 0; i < 4; ++i) {
    r[i] = _mm_loadu_si128((const __m128i *)(input + i * 8));
  }
  {
    const __m128i a0 = _mm_unpacklo_epi32(r[0], r[1]);
    const __m128i a1 = _mm_unpackhi_epi32(r[0], r[1]);
    const __m128i a2 = _mm_unpacklo_epi32(r[2], r[3]);
    const __m128i a3 = _mm_unpackhi_epi32(r[2], r[3]);
    t[0] = _mm_unpacklo_epi64(a0, a2);
    t[1] = _mm_unpackhi_epi64(a0, a2);
    t[2] = _mm_unpacklo_epi64(a1, a3);
    t[3] = _mm_unpackhi_epi64(a1, a3);
  }
  // Zero-extend 4-col vectors into low lanes of 8-col AVX2 vectors for pass 1.
  for (i = 0; i < 4; ++i) {
    io[i] = _mm256_inserti128_si256(zero, t[i], 0);
  }
  highbd_idct8_half_8col_avx2(io, io);
  for (i = 0; i < 8; ++i) {
    c_out[i] = _mm256_castsi256_si128(io[i]);
  }

  // Transpose two 4x4 blocks (c_out[0..3] and c_out[4..7]) into io[0..3] (8
  // wide).
  {
    const __m128i a0 = _mm_unpacklo_epi32(c_out[0], c_out[1]);
    const __m128i a1 = _mm_unpackhi_epi32(c_out[0], c_out[1]);
    const __m128i a2 = _mm_unpacklo_epi32(c_out[2], c_out[3]);
    const __m128i a3 = _mm_unpackhi_epi32(c_out[2], c_out[3]);
    const __m128i b0 = _mm_unpacklo_epi32(c_out[4], c_out[5]);
    const __m128i b1 = _mm_unpackhi_epi32(c_out[4], c_out[5]);
    const __m128i b2 = _mm_unpacklo_epi32(c_out[6], c_out[7]);
    const __m128i b3 = _mm_unpackhi_epi32(c_out[6], c_out[7]);

    io[0] = _mm256_inserti128_si256(
        _mm256_castsi128_si256(_mm_unpacklo_epi64(a0, a2)),
        _mm_unpacklo_epi64(b0, b2), 1);
    io[1] = _mm256_inserti128_si256(
        _mm256_castsi128_si256(_mm_unpackhi_epi64(a0, a2)),
        _mm_unpackhi_epi64(b0, b2), 1);
    io[2] = _mm256_inserti128_si256(
        _mm256_castsi128_si256(_mm_unpacklo_epi64(a1, a3)),
        _mm_unpacklo_epi64(b1, b3), 1);
    io[3] = _mm256_inserti128_si256(
        _mm256_castsi128_si256(_mm_unpackhi_epi64(a1, a3)),
        _mm_unpackhi_epi64(b1, b3), 1);
  }

  // Pass 2: all 8 columns simultaneously.
  highbd_idct8_half_8col_avx2(io, io);
  for (i = 0; i < 8; ++i) {
    recon_and_store_8_avx2(io[i], dest + i * stride, &vrnd, 5, &vmax);
  }
}

void vpx_highbd_idct16x16_256_add_avx2(const tran_low_t *input, uint16_t *dest,
                                       int stride, int bd) {
  DECLARE_ALIGNED(32, int32_t, tmp[16 * 16]);
  const __m256i vrnd = _mm256_set1_epi32(32);
  __m128i vmax;
  int chunk, i;
  assert(input != NULL);
  assert(dest != NULL);
  assert(stride >= 16);
  assert(bd == 8 || bd == 10 || bd == 12);
  assert(((uintptr_t)tmp & 0x1f) == 0);

  if (bd == 8) {
#if HAVE_SSE4_1
    vpx_highbd_idct16x16_256_add_sse4_1(input, dest, stride, bd);
#else
    vpx_highbd_idct16x16_256_add_c(input, dest, stride, bd);
#endif
    return;
  }

  vmax = _mm_set1_epi16((int16_t)((1 << bd) - 1));

  // Pass 1: transform rows (2 chunks of 8 rows, loading and transposing 8x8).
  for (chunk = 0; chunk < 16; chunk += 8) {
    __m256i in[16], out[16];
    for (i = 0; i < 8; ++i) {
      in[i] = _mm256_loadu_si256((const __m256i *)(input + (chunk + i) * 16));
      in[8 + i] =
          _mm256_loadu_si256((const __m256i *)(input + (chunk + i) * 16 + 8));
    }
    transpose_32bit_8x8_avx2(&in[0], &in[0]);
    transpose_32bit_8x8_avx2(&in[8], &in[8]);
    highbd_idct16_8col_avx2(in, out);
    transpose_32bit_8x8_avx2(&out[0], &out[0]);
    transpose_32bit_8x8_avx2(&out[8], &out[8]);
    for (i = 0; i < 8; ++i) {
      _mm256_store_si256((__m256i *)(tmp + (chunk + i) * 16), out[i]);
      _mm256_store_si256((__m256i *)(tmp + (chunk + i) * 16 + 8), out[8 + i]);
    }
  }

  // Pass 2: transform columns (2 chunks of 8 columns).
  for (chunk = 0; chunk < 16; chunk += 8) {
    __m256i in[16], out[16];
    for (i = 0; i < 16; ++i) {
      in[i] = _mm256_load_si256((const __m256i *)(tmp + i * 16 + chunk));
    }
    highbd_idct16_8col_avx2(in, out);
    for (i = 0; i < 16; ++i) {
      recon_and_store_8_avx2(out[i], dest + i * stride + chunk, &vrnd, 6,
                             &vmax);
    }
  }
}

void vpx_highbd_idct16x16_38_add_avx2(const tran_low_t *input, uint16_t *dest,
                                      int stride, int bd) {
  DECLARE_ALIGNED(32, int32_t, tmp[8 * 16]);
  const __m256i zero = _mm256_setzero_si256();
  const __m256i vrnd = _mm256_set1_epi32(32);
  __m128i vmax;
  __m256i in[16], out[16];
  int chunk, i;
  assert(input != NULL);
  assert(dest != NULL);
  assert(stride >= 16);
  assert(bd == 8 || bd == 10 || bd == 12);
  assert(((uintptr_t)tmp & 0x1f) == 0);

  if (bd == 8) {
#if HAVE_SSE4_1
    vpx_highbd_idct16x16_38_add_sse4_1(input, dest, stride, bd);
#else
    vpx_highbd_idct16x16_38_add_c(input, dest, stride, bd);
#endif
    return;
  }

  vmax = _mm_set1_epi16((int16_t)((1 << bd) - 1));

  // Only top-left 8x8 can be non-zero.
  for (i = 0; i < 8; ++i) {
    in[i] = _mm256_loadu_si256((const __m256i *)(input + i * 16));
    in[8 + i] = zero;
  }
  transpose_32bit_8x8_avx2(&in[0], &in[0]);
  highbd_idct16_8col_avx2(in, out);
  transpose_32bit_8x8_avx2(&out[0], &out[0]);
  transpose_32bit_8x8_avx2(&out[8], &out[8]);
  for (i = 0; i < 8; ++i) {
    _mm256_store_si256((__m256i *)(tmp + i * 16), out[i]);
    _mm256_store_si256((__m256i *)(tmp + i * 16 + 8), out[8 + i]);
  }

  for (i = 8; i < 16; ++i) in[i] = zero;
  for (chunk = 0; chunk < 16; chunk += 8) {
    for (i = 0; i < 8; ++i) {
      in[i] = _mm256_load_si256((const __m256i *)(tmp + i * 16 + chunk));
    }
    highbd_idct16_8col_avx2(in, out);
    for (i = 0; i < 16; ++i) {
      recon_and_store_8_avx2(out[i], dest + i * stride + chunk, &vrnd, 6,
                             &vmax);
    }
  }
}

void vpx_highbd_idct16x16_10_add_avx2(const tran_low_t *input, uint16_t *dest,
                                      int stride, int bd) {
  DECLARE_ALIGNED(32, int32_t, tmp[4 * 16]);
  const __m256i zero = _mm256_setzero_si256();
  const __m256i vrnd = _mm256_set1_epi32(32);
  __m128i vmax;
  __m128i r[4];
  __m256i in[16], out[16];
  int chunk, i;
  assert(input != NULL);
  assert(dest != NULL);
  assert(stride >= 16);
  assert(bd == 8 || bd == 10 || bd == 12);
  assert(((uintptr_t)tmp & 0x1f) == 0);

  if (bd == 8) {
#if HAVE_SSE4_1
    vpx_highbd_idct16x16_10_add_sse4_1(input, dest, stride, bd);
#else
    vpx_highbd_idct16x16_10_add_c(input, dest, stride, bd);
#endif
    return;
  }

  vmax = _mm_set1_epi16((int16_t)((1 << bd) - 1));

  // Zero-extend 4x4 into low lanes of in[0..3].
  for (i = 0; i < 4; ++i) {
    r[i] = _mm_loadu_si128((const __m128i *)(input + i * 16));
  }
  {
    const __m128i a0 = _mm_unpacklo_epi32(r[0], r[1]);
    const __m128i a1 = _mm_unpackhi_epi32(r[0], r[1]);
    const __m128i a2 = _mm_unpacklo_epi32(r[2], r[3]);
    const __m128i a3 = _mm_unpackhi_epi32(r[2], r[3]);
    in[0] = _mm256_inserti128_si256(zero, _mm_unpacklo_epi64(a0, a2), 0);
    in[1] = _mm256_inserti128_si256(zero, _mm_unpackhi_epi64(a0, a2), 0);
    in[2] = _mm256_inserti128_si256(zero, _mm_unpacklo_epi64(a1, a3), 0);
    in[3] = _mm256_inserti128_si256(zero, _mm_unpackhi_epi64(a1, a3), 0);
  }
  for (i = 4; i < 16; ++i) in[i] = zero;
  highbd_idct16_8col_avx2(in, out);

  // Transpose 4x16 (low 128b of out[0..15]) into tmp[0..3][0..15].
  for (chunk = 0; chunk < 16; chunk += 4) {
    const __m128i c0 = _mm256_castsi256_si128(out[chunk + 0]);
    const __m128i c1 = _mm256_castsi256_si128(out[chunk + 1]);
    const __m128i c2 = _mm256_castsi256_si128(out[chunk + 2]);
    const __m128i c3 = _mm256_castsi256_si128(out[chunk + 3]);
    const __m128i a0 = _mm_unpacklo_epi32(c0, c1);
    const __m128i a1 = _mm_unpackhi_epi32(c0, c1);
    const __m128i a2 = _mm_unpacklo_epi32(c2, c3);
    const __m128i a3 = _mm_unpackhi_epi32(c2, c3);
    _mm_storeu_si128((__m128i *)(tmp + 0 * 16 + chunk),
                     _mm_unpacklo_epi64(a0, a2));
    _mm_storeu_si128((__m128i *)(tmp + 1 * 16 + chunk),
                     _mm_unpackhi_epi64(a0, a2));
    _mm_storeu_si128((__m128i *)(tmp + 2 * 16 + chunk),
                     _mm_unpacklo_epi64(a1, a3));
    _mm_storeu_si128((__m128i *)(tmp + 3 * 16 + chunk),
                     _mm_unpackhi_epi64(a1, a3));
  }

  for (i = 4; i < 16; ++i) in[i] = zero;
  for (chunk = 0; chunk < 16; chunk += 8) {
    for (i = 0; i < 4; ++i) {
      in[i] = _mm256_load_si256((const __m256i *)(tmp + i * 16 + chunk));
    }
    highbd_idct16_8col_avx2(in, out);
    for (i = 0; i < 16; ++i) {
      recon_and_store_8_avx2(out[i], dest + i * stride + chunk, &vrnd, 6,
                             &vmax);
    }
  }
}

static INLINE void highbd_idct32_8col_avx2(const __m256i *const in,
                                           __m256i *const out) {
  __m256i s1[32], s2[32];
  int i;

  // Stage 1
  s1[0] = in[0];
  s1[1] = in[16];
  s1[2] = in[8];
  s1[3] = in[24];
  s1[4] = in[4];
  s1[5] = in[20];
  s1[6] = in[12];
  s1[7] = in[28];
  s1[8] = in[2];
  s1[9] = in[18];
  s1[10] = in[10];
  s1[11] = in[26];
  s1[12] = in[6];
  s1[13] = in[22];
  s1[14] = in[14];
  s1[15] = in[30];

  highbd_butterfly_avx2(in[1], in[31], cospi_31_64, cospi_1_64, &s1[16],
                        &s1[31]);
  highbd_butterfly_avx2(in[17], in[15], cospi_15_64, cospi_17_64, &s1[17],
                        &s1[30]);
  highbd_butterfly_avx2(in[9], in[23], cospi_23_64, cospi_9_64, &s1[18],
                        &s1[29]);
  highbd_butterfly_avx2(in[25], in[7], cospi_7_64, cospi_25_64, &s1[19],
                        &s1[28]);
  highbd_butterfly_avx2(in[5], in[27], cospi_27_64, cospi_5_64, &s1[20],
                        &s1[27]);
  highbd_butterfly_avx2(in[21], in[11], cospi_11_64, cospi_21_64, &s1[21],
                        &s1[26]);
  highbd_butterfly_avx2(in[13], in[19], cospi_19_64, cospi_13_64, &s1[22],
                        &s1[25]);
  highbd_butterfly_avx2(in[29], in[3], cospi_3_64, cospi_29_64, &s1[23],
                        &s1[24]);

  // Stage 2
  for (i = 0; i < 8; ++i) s2[i] = s1[i];
  highbd_butterfly_avx2(s1[8], s1[15], cospi_30_64, cospi_2_64, &s2[8],
                        &s2[15]);
  highbd_butterfly_avx2(s1[9], s1[14], cospi_14_64, cospi_18_64, &s2[9],
                        &s2[14]);
  highbd_butterfly_avx2(s1[10], s1[13], cospi_22_64, cospi_10_64, &s2[10],
                        &s2[13]);
  highbd_butterfly_avx2(s1[11], s1[12], cospi_6_64, cospi_26_64, &s2[11],
                        &s2[12]);
  for (i = 16; i < 32; i += 4) {
    s2[i + 0] = _mm256_add_epi32(s1[i + 0], s1[i + 1]);
    s2[i + 1] = _mm256_sub_epi32(s1[i + 0], s1[i + 1]);
    s2[i + 2] = _mm256_sub_epi32(s1[i + 3], s1[i + 2]);
    s2[i + 3] = _mm256_add_epi32(s1[i + 2], s1[i + 3]);
  }

  // Stage 3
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
  s1[16] = s2[16];
  s1[31] = s2[31];
  highbd_butterfly_avx2(s2[30], s2[17], cospi_28_64, cospi_4_64, &s1[17],
                        &s1[30]);
  highbd_butterfly_avx2(s2[29], s2[18], -cospi_4_64, cospi_28_64, &s1[18],
                        &s1[29]);
  s1[19] = s2[19];
  s1[20] = s2[20];
  highbd_butterfly_avx2(s2[26], s2[21], cospi_12_64, cospi_20_64, &s1[21],
                        &s1[26]);
  highbd_butterfly_avx2(s2[25], s2[22], -cospi_20_64, cospi_12_64, &s1[22],
                        &s1[25]);
  s1[23] = s2[23];
  s1[24] = s2[24];
  s1[27] = s2[27];
  s1[28] = s2[28];

  // Stage 4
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
  for (i = 16; i < 32; i += 8) {
    s2[i + 0] = _mm256_add_epi32(s1[i + 0], s1[i + 3]);
    s2[i + 1] = _mm256_add_epi32(s1[i + 1], s1[i + 2]);
    s2[i + 2] = _mm256_sub_epi32(s1[i + 1], s1[i + 2]);
    s2[i + 3] = _mm256_sub_epi32(s1[i + 0], s1[i + 3]);
    s2[i + 4] = _mm256_sub_epi32(s1[i + 7], s1[i + 4]);
    s2[i + 5] = _mm256_sub_epi32(s1[i + 6], s1[i + 5]);
    s2[i + 6] = _mm256_add_epi32(s1[i + 5], s1[i + 6]);
    s2[i + 7] = _mm256_add_epi32(s1[i + 4], s1[i + 7]);
  }

  // Stage 5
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
  s1[16] = s2[16];
  s1[17] = s2[17];
  highbd_butterfly_avx2(s2[29], s2[18], cospi_24_64, cospi_8_64, &s1[18],
                        &s1[29]);
  highbd_butterfly_avx2(s2[28], s2[19], cospi_24_64, cospi_8_64, &s1[19],
                        &s1[28]);
  highbd_butterfly_avx2(s2[27], s2[20], -cospi_8_64, cospi_24_64, &s1[20],
                        &s1[27]);
  highbd_butterfly_avx2(s2[26], s2[21], -cospi_8_64, cospi_24_64, &s1[21],
                        &s1[26]);
  s1[22] = s2[22];
  s1[23] = s2[23];
  s1[24] = s2[24];
  s1[25] = s2[25];
  s1[30] = s2[30];
  s1[31] = s2[31];

  // Stage 6
  for (i = 0; i < 4; ++i) {
    s2[i] = _mm256_add_epi32(s1[i], s1[7 - i]);
    s2[7 - i] = _mm256_sub_epi32(s1[i], s1[7 - i]);
  }
  s2[8] = s1[8];
  s2[9] = s1[9];
  highbd_butterfly_avx2(s1[13], s1[10], cospi_16_64, cospi_16_64, &s2[10],
                        &s2[13]);
  highbd_butterfly_avx2(s1[12], s1[11], cospi_16_64, cospi_16_64, &s2[11],
                        &s2[12]);
  s2[14] = s1[14];
  s2[15] = s1[15];
  for (i = 0; i < 4; ++i) {
    s2[16 + i] = _mm256_add_epi32(s1[16 + i], s1[23 - i]);
    s2[23 - i] = _mm256_sub_epi32(s1[16 + i], s1[23 - i]);
    s2[24 + i] = _mm256_sub_epi32(s1[31 - i], s1[24 + i]);
    s2[31 - i] = _mm256_add_epi32(s1[24 + i], s1[31 - i]);
  }

  // Stage 7
  for (i = 0; i < 8; ++i) {
    s1[i] = _mm256_add_epi32(s2[i], s2[15 - i]);
    s1[15 - i] = _mm256_sub_epi32(s2[i], s2[15 - i]);
  }
  for (i = 16; i < 20; ++i) s1[i] = s2[i];
  highbd_butterfly_avx2(s2[27], s2[20], cospi_16_64, cospi_16_64, &s1[20],
                        &s1[27]);
  highbd_butterfly_avx2(s2[26], s2[21], cospi_16_64, cospi_16_64, &s1[21],
                        &s1[26]);
  highbd_butterfly_avx2(s2[25], s2[22], cospi_16_64, cospi_16_64, &s1[22],
                        &s1[25]);
  highbd_butterfly_avx2(s2[24], s2[23], cospi_16_64, cospi_16_64, &s1[23],
                        &s1[24]);
  for (i = 28; i < 32; ++i) s1[i] = s2[i];

  // Stage 8
  for (i = 0; i < 16; ++i) {
    out[i] = _mm256_add_epi32(s1[i], s1[31 - i]);
    out[31 - i] = _mm256_sub_epi32(s1[i], s1[31 - i]);
  }
}

static INLINE void highbd_idct32x32_impl_avx2(const tran_low_t *input,
                                              uint16_t *dest, int stride,
                                              int bd, int nz_rows,
                                              int nz_cols) {
  DECLARE_ALIGNED(32, int32_t, tmp[32 * 32]);
  const __m256i zero = _mm256_setzero_si256();
  const __m256i vrnd = _mm256_set1_epi32(32);
  const __m128i vmax = _mm_set1_epi16((int16_t)((1 << bd) - 1));
  int chunk, i, block;
  assert(((uintptr_t)tmp & 0x1f) == 0);

  // Pass 1: transform first nz_rows rows in chunks of 8.
  for (chunk = 0; chunk < nz_rows; chunk += 8) {
    __m256i in[32], out[32];
    for (block = 0; block < nz_cols; block += 8) {
      for (i = 0; i < 8; ++i) {
        in[block + i] = _mm256_loadu_si256(
            (const __m256i *)(input + (chunk + i) * 32 + block));
      }
      transpose_32bit_8x8_avx2(&in[block], &in[block]);
    }
    for (i = nz_cols; i < 32; ++i) in[i] = zero;
    highbd_idct32_8col_avx2(in, out);
    for (block = 0; block < 32; block += 8) {
      transpose_32bit_8x8_avx2(&out[block], &out[block]);
      for (i = 0; i < 8; ++i) {
        _mm256_store_si256((__m256i *)(tmp + (chunk + i) * 32 + block),
                           out[block + i]);
      }
    }
  }

  // Pass 2: transform all 32 columns in chunks of 8.
  for (chunk = 0; chunk < 32; chunk += 8) {
    __m256i in[32], out[32];
    for (i = 0; i < nz_rows; ++i) {
      in[i] = _mm256_load_si256((const __m256i *)(tmp + i * 32 + chunk));
    }
    for (i = nz_rows; i < 32; ++i) in[i] = zero;
    highbd_idct32_8col_avx2(in, out);
    for (i = 0; i < 32; ++i) {
      recon_and_store_8_avx2(out[i], dest + i * stride + chunk, &vrnd, 6,
                             &vmax);
    }
  }
}

void vpx_highbd_idct32x32_1024_add_avx2(const tran_low_t *input, uint16_t *dest,
                                        int stride, int bd) {
  assert(input != NULL);
  assert(dest != NULL);
  assert(stride >= 32);
  assert(bd == 8 || bd == 10 || bd == 12);
  if (bd == 8) {
#if HAVE_SSE4_1
    vpx_highbd_idct32x32_1024_add_sse4_1(input, dest, stride, bd);
#else
    vpx_highbd_idct32x32_1024_add_c(input, dest, stride, bd);
#endif
    return;
  }
  highbd_idct32x32_impl_avx2(input, dest, stride, bd, 32, 32);
}

void vpx_highbd_idct32x32_135_add_avx2(const tran_low_t *input, uint16_t *dest,
                                       int stride, int bd) {
  assert(input != NULL);
  assert(dest != NULL);
  assert(stride >= 32);
  assert(bd == 8 || bd == 10 || bd == 12);
  if (bd == 8) {
#if HAVE_SSE4_1
    vpx_highbd_idct32x32_135_add_sse4_1(input, dest, stride, bd);
#else
    vpx_highbd_idct32x32_135_add_c(input, dest, stride, bd);
#endif
    return;
  }
  highbd_idct32x32_impl_avx2(input, dest, stride, bd, 16, 16);
}

void vpx_highbd_idct32x32_34_add_avx2(const tran_low_t *input, uint16_t *dest,
                                      int stride, int bd) {
  assert(input != NULL);
  assert(dest != NULL);
  assert(stride >= 32);
  assert(bd == 8 || bd == 10 || bd == 12);
  if (bd == 8) {
#if HAVE_SSE4_1
    vpx_highbd_idct32x32_34_add_sse4_1(input, dest, stride, bd);
#else
    vpx_highbd_idct32x32_34_add_c(input, dest, stride, bd);
#endif
    return;
  }
  highbd_idct32x32_impl_avx2(input, dest, stride, bd, 8, 8);
}

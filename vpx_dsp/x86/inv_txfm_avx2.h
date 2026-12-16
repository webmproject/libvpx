/*
 *  Copyright (c) 2026 The WebM project authors. All Rights Reserved.
 *
 *  Use of this source code is governed by a BSD-style license
 *  that can be found in the LICENSE file in the root of the source
 *  tree. An additional intellectual property rights grant can be found
 *  in the file PATENTS.  All contributing project authors may
 *  be found in the AUTHORS file in the root of the source tree.
 */

#ifndef VPX_VPX_DSP_X86_INV_TXFM_AVX2_H_
#define VPX_VPX_DSP_X86_INV_TXFM_AVX2_H_

#include <immintrin.h>  // AVX2

#include "./vpx_config.h"
#include "vpx_dsp/txfm_common.h"
#include "vpx_dsp/x86/txfm_common_avx2.h"
#include "vpx_ports/compiler_attributes.h"

static INLINE __m256i dct_round_shift_avx2(const __m256i in) {
  const __m256i t = _mm256_add_epi32(in, _mm256_set1_epi32(DCT_CONST_ROUNDING));
  return _mm256_srai_epi32(t, DCT_CONST_BITS);
}

static INLINE __m256i idct_madd_round_shift_avx2(const __m256i in,
                                                 const __m256i cospi) {
  const __m256i t = _mm256_madd_epi16(in, cospi);
  return dct_round_shift_avx2(t);
}

// Calculate the dot product between in0/1 and x and wrap to short.
static INLINE __m256i idct_calc_wraplow_avx2(const __m256i in0,
                                             const __m256i in1,
                                             const __m256i x) {
  const __m256i t0 = idct_madd_round_shift_avx2(in0, x);
  const __m256i t1 = idct_madd_round_shift_avx2(in1, x);
  return _mm256_packs_epi32(t0, t1);
}

// Multiply elements by constants and add them together.
static INLINE void butterfly_avx2(const __m256i in0, const __m256i in1, int c0,
                                  int c1, __m256i *const out0,
                                  __m256i *const out1) {
  const __m256i cst0 = pair_set_epi16_avx2(c0, -c1);
  const __m256i cst1 = pair_set_epi16_avx2(c1, c0);
  const __m256i lo = _mm256_unpacklo_epi16(in0, in1);
  const __m256i hi = _mm256_unpackhi_epi16(in0, in1);
  *out0 = idct_calc_wraplow_avx2(lo, hi, cst0);
  *out1 = idct_calc_wraplow_avx2(lo, hi, cst1);
}

VPX_NOINLINE void vpx_idct16_16col_avx2(__m256i *io);

#endif  // VPX_VPX_DSP_X86_INV_TXFM_AVX2_H_

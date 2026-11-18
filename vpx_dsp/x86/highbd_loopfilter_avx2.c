/*
 *  Copyright (c) 2026 The WebM project authors. All Rights Reserved.
 *
 *  Use of this source code is governed by a BSD-style license
 *  that can be found in the LICENSE file in the root of the source
 *  tree. An additional intellectual property rights grant can be found
 *  in the file PATENTS.  All contributing project authors may
 *  be found in the AUTHORS file in the root of the source tree.
 */

#include "./vpx_config.h"

#include <assert.h>
#include <immintrin.h>
#include <stddef.h>

#include "./vpx_dsp_rtcd.h"
#include "vpx/vpx_integer.h"
#include "vpx_ports/mem.h"

static INLINE __m256i highbd_abs_diff_avx2(const __m256i a, const __m256i b) {
  return _mm256_abs_epi16(_mm256_sub_epi16(a, b));
}

static INLINE __m256i highbd_clamp_s16_avx2(const __m256i val,
                                            const __m256i min_val,
                                            const __m256i max_val) {
  return _mm256_min_epi16(_mm256_max_epi16(val, min_val), max_val);
}

static INLINE __m128i highbd_clamp_s16_sse2(const __m128i val,
                                            const __m128i min_val,
                                            const __m128i max_val) {
  return _mm_min_epi16(_mm_max_epi16(val, min_val), max_val);
}

static INLINE __m256i pack_m128i_avx2(const __m128i lo, const __m128i hi) {
  return _mm256_inserti128_si256(_mm256_castsi128_si256(lo), hi, 1);
}

static INLINE __m256i highbd_pack_thresh_avx2(const uint8_t *t0,
                                              const uint8_t *t1, int shift) {
  return pack_m128i_avx2(_mm_set1_epi16((int16_t)(*t0 << shift)),
                         _mm_set1_epi16((int16_t)(*t1 << shift)));
}

static INLINE __m256i swap_lanes_avx2(const __m256i a) {
  return _mm256_permute2x128_si256(a, a, 0x01);
}

// Computes filter mask and hev mask for 8 edges packed as qp[k] = [p_k, q_k].
// Outputs symmetric masks (identical in both 128-bit lanes) in *mask and *hev.
static INLINE void highbd_filter_hev_mask_qp_avx2(const __m256i *qp /*qp[4]*/,
                                                  const __m256i *thresh_v,
                                                  const __m256i *limit_v,
                                                  const __m256i *blimit_v,
                                                  __m256i *const mask,
                                                  __m256i *const hev) {
  const __m256i zero = _mm256_setzero_si256();
  const __m256i qp0 = qp[0];
  const __m256i qp1 = qp[1];
  const __m256i qp2 = qp[2];
  const __m256i qp3 = qp[3];
  const __m256i pq0 = swap_lanes_avx2(qp0);
  const __m256i pq1 = swap_lanes_avx2(qp1);
  const __m256i abs_qp10 = highbd_abs_diff_avx2(qp1, qp0);
  const __m256i abs_qp10_max =
      _mm256_max_epi16(abs_qp10, swap_lanes_avx2(abs_qp10));
  const __m256i abs_p0q0 = highbd_abs_diff_avx2(qp0, pq0);
  const __m256i abs_p1q1 = highbd_abs_diff_avx2(qp1, pq1);
  const __m256i outer = _mm256_add_epi16(_mm256_add_epi16(abs_p0q0, abs_p0q0),
                                         _mm256_srli_epi16(abs_p1q1, 1));
  const __m256i mask_outer = _mm256_cmpgt_epi16(outer, *blimit_v);
  const __m256i abs_qp21 = highbd_abs_diff_avx2(qp2, qp1);
  const __m256i abs_qp32 = highbd_abs_diff_avx2(qp3, qp2);
  __m256i max_inner = _mm256_max_epi16(abs_qp21, abs_qp32);
  __m256i mask_inner;

  *hev = _mm256_cmpgt_epi16(abs_qp10_max, *thresh_v);

  max_inner = _mm256_max_epi16(max_inner, swap_lanes_avx2(max_inner));
  max_inner = _mm256_max_epi16(max_inner, abs_qp10_max);
  mask_inner = _mm256_cmpgt_epi16(max_inner, *limit_v);

  *mask = _mm256_cmpeq_epi16(_mm256_or_si256(mask_outer, mask_inner), zero);
}

// Applies highbd_filter4 to 8 edges packed as qp[0] = [p0, q0], qp[1] = [p1,
// q1].
static INLINE void highbd_filter4_qp_avx2(const __m256i *qp /*qp[2]*/,
                                          const __m256i *mask,
                                          const __m256i *hev, int bd,
                                          __m256i *const qp0_out,
                                          __m256i *const qp1_out) {
  const int shift = bd - 8;
  const __m128i zero128 = _mm_setzero_si128();
  const __m128i one128 = _mm_set1_epi16(1);
  const __m128i three128 = _mm_set1_epi16(3);
  const __m128i four128 = _mm_set1_epi16(4);
  const __m128i min_s = _mm_set1_epi16((int16_t)(-(0x80 << shift)));
  const __m128i max_s = _mm_set1_epi16((int16_t)((0x80 << shift) - 1));
  const __m256i zero256 = _mm256_setzero_si256();
  const __m256i max_pixel = _mm256_set1_epi16((int16_t)((1 << bd) - 1));
  const __m128i p0 = _mm256_castsi256_si128(qp[0]);
  const __m128i q0 = _mm256_extracti128_si256(qp[0], 1);
  const __m128i p1 = _mm256_castsi256_si128(qp[1]);
  const __m128i q1 = _mm256_extracti128_si256(qp[1], 1);
  const __m128i hev128 = _mm256_castsi256_si128(*hev);
  const __m128i mask128 = _mm256_castsi256_si128(*mask);
  const __m128i d = _mm_sub_epi16(q0, p0);
  __m128i filt = highbd_clamp_s16_sse2(_mm_sub_epi16(p1, q1), min_s, max_s);
  __m128i filter1, filter2, filt_outer;
  __m256i delta0, delta1;

  filt = _mm_and_si128(filt, hev128);
  filt = _mm_add_epi16(filt, _mm_add_epi16(d, _mm_add_epi16(d, d)));
  filt = highbd_clamp_s16_sse2(filt, min_s, max_s);
  filt = _mm_and_si128(filt, mask128);

  filter1 =
      _mm_srai_epi16(_mm_min_epi16(_mm_add_epi16(filt, four128), max_s), 3);
  filter2 =
      _mm_srai_epi16(_mm_min_epi16(_mm_add_epi16(filt, three128), max_s), 3);

  delta0 = pack_m128i_avx2(filter2, _mm_sub_epi16(zero128, filter1));
  *qp0_out = highbd_clamp_s16_avx2(_mm256_add_epi16(qp[0], delta0), zero256,
                                   max_pixel);

  filt_outer = _mm_andnot_si128(
      hev128, _mm_srai_epi16(_mm_add_epi16(filter1, one128), 1));
  delta1 = pack_m128i_avx2(filt_outer, _mm_sub_epi16(zero128, filt_outer));
  *qp1_out = highbd_clamp_s16_avx2(_mm256_add_epi16(qp[1], delta1), zero256,
                                   max_pixel);
}

static INLINE __m256i highbd_flat_mask4_qp_avx2(const __m256i *qp /*qp[4]*/,
                                                const __m256i *flat_thresh) {
  const __m256i abs10 = highbd_abs_diff_avx2(qp[1], qp[0]);
  const __m256i abs20 = highbd_abs_diff_avx2(qp[2], qp[0]);
  const __m256i abs30 = highbd_abs_diff_avx2(qp[3], qp[0]);
  __m256i max_d = _mm256_max_epi16(abs10, _mm256_max_epi16(abs20, abs30));
  max_d = _mm256_max_epi16(max_d, swap_lanes_avx2(max_d));
  return _mm256_cmpeq_epi16(_mm256_cmpgt_epi16(max_d, *flat_thresh),
                            _mm256_setzero_si256());
}

static INLINE __m256i highbd_flat_mask5_qp_avx2(const __m256i *qp /*qp[8]*/,
                                                const __m256i *flat_thresh) {
  const __m256i abs40 = highbd_abs_diff_avx2(qp[4], qp[0]);
  const __m256i abs50 = highbd_abs_diff_avx2(qp[5], qp[0]);
  const __m256i abs60 = highbd_abs_diff_avx2(qp[6], qp[0]);
  const __m256i abs70 = highbd_abs_diff_avx2(qp[7], qp[0]);
  __m256i max_d = _mm256_max_epi16(_mm256_max_epi16(abs40, abs50),
                                   _mm256_max_epi16(abs60, abs70));
  max_d = _mm256_max_epi16(max_d, swap_lanes_avx2(max_d));
  return _mm256_cmpeq_epi16(_mm256_cmpgt_epi16(max_d, *flat_thresh),
                            _mm256_setzero_si256());
}

// Filters 8 edges (in-register) for filter8 on packed qp[0..3] = [p_k, q_k].
// Returns the masked 7-tap flat mask (masked with outer/inner filter mask).
static INLINE __m256i
highbd_filter8_qp_avx2(const __m256i *qp /*qp[4]*/, const __m256i *thresh_v,
                       const __m256i *limit_v, const __m256i *blimit_v, int bd,
                       __m256i *const qp_out /*qp_out[3]*/) {
  const int shift = bd - 8;
  const __m256i flat_thresh = _mm256_set1_epi16((int16_t)(1 << shift));
  const __m256i four = _mm256_set1_epi16(4);
  const __m256i sum_012 =
      _mm256_add_epi16(qp[0], _mm256_add_epi16(qp[1], qp[2]));
  const __m256i qp3_x2 = _mm256_add_epi16(qp[3], qp[3]);
  __m256i mask, hev, qp0_f4, qp1_f4, flat, sum_7;
  __m256i flat_qp0, flat_qp1, flat_qp2;

  highbd_filter_hev_mask_qp_avx2(qp, thresh_v, limit_v, blimit_v, &mask, &hev);
  highbd_filter4_qp_avx2(qp, &mask, &hev, bd, &qp0_f4, &qp1_f4);

  flat = _mm256_and_si256(highbd_flat_mask4_qp_avx2(qp, &flat_thresh), mask);

  sum_7 = _mm256_add_epi16(four,
                           _mm256_add_epi16(sum_012, swap_lanes_avx2(sum_012)));
  flat_qp0 = _mm256_srli_epi16(
      _mm256_add_epi16(sum_7, _mm256_add_epi16(qp[3], qp[0])), 3);
  sum_7 = _mm256_sub_epi16(sum_7, swap_lanes_avx2(qp[2]));
  flat_qp1 = _mm256_srli_epi16(
      _mm256_add_epi16(sum_7, _mm256_add_epi16(qp3_x2, qp[1])), 3);
  sum_7 = _mm256_sub_epi16(sum_7, swap_lanes_avx2(qp[1]));
  flat_qp2 = _mm256_srli_epi16(
      _mm256_add_epi16(
          sum_7, _mm256_add_epi16(_mm256_add_epi16(qp3_x2, qp[3]), qp[2])),
      3);

  qp_out[0] = _mm256_blendv_epi8(qp0_f4, flat_qp0, flat);
  qp_out[1] = _mm256_blendv_epi8(qp1_f4, flat_qp1, flat);
  qp_out[2] = _mm256_blendv_epi8(qp[2], flat_qp2, flat);
  return flat;
}

// Filters 8 edges (in-register) for filter16 on packed qp[0..7] = [p_k, q_k].
// Writes filtered results back into qp_out[0..6] (qp[7] is unmodified).
static INLINE void highbd_filter16_qp_avx2(
    const __m256i *qp /*qp[8]*/, const __m256i *thresh_v,
    const __m256i *limit_v, const __m256i *blimit_v, int bd,
    __m256i *const qp_out /*qp_out[7]*/) {
  const int shift = bd - 8;
  const __m256i flat_thresh = _mm256_set1_epi16((int16_t)(1 << shift));
  const __m256i eight = _mm256_set1_epi16(8);
  const __m256i sum_012 =
      _mm256_add_epi16(qp[0], _mm256_add_epi16(qp[1], qp[2]));
  const __m256i sum_3456 = _mm256_add_epi16(_mm256_add_epi16(qp[3], qp[4]),
                                            _mm256_add_epi16(qp[5], qp[6]));
  const __m256i sum_0_6 = _mm256_add_epi16(sum_012, sum_3456);
  const __m256i flat =
      highbd_filter8_qp_avx2(qp, thresh_v, limit_v, blimit_v, bd, qp_out);
  const __m256i flat2 =
      _mm256_and_si256(highbd_flat_mask5_qp_avx2(qp, &flat_thresh), flat);
  __m256i sum_15;
  int k;

  // For bd <= 12 ([0, 4095]), the 15-tap sum peaks at 16 * 4095 + 8 = 65528 <=
  // UINT16_MAX (exceeding INT16_MAX), so correctness relies on modular 16-bit
  // add/sub and unsigned _mm256_srli_epi16(..., 4).
  sum_15 = _mm256_add_epi16(
      eight, _mm256_add_epi16(sum_0_6, swap_lanes_avx2(sum_0_6)));
  sum_15 = _mm256_add_epi16(sum_15, qp[7]);
  for (k = 0; k < 7; ++k) {
    const __m256i f8_k = (k < 3) ? qp_out[k] : qp[k];
    const __m256i f15_k = _mm256_srli_epi16(_mm256_add_epi16(sum_15, qp[k]), 4);
    qp_out[k] = _mm256_blendv_epi8(f8_k, f15_k, flat2);
    if (k < 6) {
      sum_15 = _mm256_add_epi16(
          _mm256_sub_epi16(sum_15, swap_lanes_avx2(qp[6 - k])), qp[7]);
    }
  }
}

void vpx_highbd_lpf_horizontal_16_avx2(uint16_t *s, int pitch,
                                       const uint8_t *blimit,
                                       const uint8_t *limit,
                                       const uint8_t *thresh, int bd) {
  int shift, k;
  __m256i thresh_v, limit_v, blimit_v;
  __m256i qp[8], qp_out[7];

  assert(s != NULL && blimit != NULL && limit != NULL && thresh != NULL);
  assert(bd == 8 || bd == 10 || bd == 12);

  shift = bd - 8;
  thresh_v = _mm256_set1_epi16((int16_t)(*thresh << shift));
  limit_v = _mm256_set1_epi16((int16_t)(*limit << shift));
  blimit_v = _mm256_set1_epi16((int16_t)(*blimit << shift));

  for (k = 0; k < 8; ++k) {
    const __m128i p = _mm_loadu_si128((const __m128i *)(s - (k + 1) * pitch));
    const __m128i q = _mm_loadu_si128((const __m128i *)(s + k * pitch));
    qp[k] = pack_m128i_avx2(p, q);
  }

  highbd_filter16_qp_avx2(qp, &thresh_v, &limit_v, &blimit_v, bd, qp_out);

  for (k = 0; k < 7; ++k) {
    _mm_storeu_si128((__m128i *)(s - (k + 1) * pitch),
                     _mm256_castsi256_si128(qp_out[k]));
    _mm_storeu_si128((__m128i *)(s + k * pitch),
                     _mm256_extracti128_si256(qp_out[k], 1));
  }
}

void vpx_highbd_lpf_horizontal_8_avx2(uint16_t *s, int pitch,
                                      const uint8_t *blimit,
                                      const uint8_t *limit,
                                      const uint8_t *thresh, int bd) {
  int shift, k;
  __m256i thresh_v, limit_v, blimit_v;
  __m256i qp[4], qp_out[3];

  assert(s != NULL && blimit != NULL && limit != NULL && thresh != NULL);
  assert(bd == 8 || bd == 10 || bd == 12);

  shift = bd - 8;
  thresh_v = _mm256_set1_epi16((int16_t)(*thresh << shift));
  limit_v = _mm256_set1_epi16((int16_t)(*limit << shift));
  blimit_v = _mm256_set1_epi16((int16_t)(*blimit << shift));

  for (k = 0; k < 4; ++k) {
    const __m128i p = _mm_loadu_si128((const __m128i *)(s - (k + 1) * pitch));
    const __m128i q = _mm_loadu_si128((const __m128i *)(s + k * pitch));
    qp[k] = pack_m128i_avx2(p, q);
  }

  highbd_filter8_qp_avx2(qp, &thresh_v, &limit_v, &blimit_v, bd, qp_out);

  for (k = 0; k < 3; ++k) {
    _mm_storeu_si128((__m128i *)(s - (k + 1) * pitch),
                     _mm256_castsi256_si128(qp_out[k]));
    _mm_storeu_si128((__m128i *)(s + k * pitch),
                     _mm256_extracti128_si256(qp_out[k], 1));
  }
}

void vpx_highbd_lpf_horizontal_4_avx2(uint16_t *s, int pitch,
                                      const uint8_t *blimit,
                                      const uint8_t *limit,
                                      const uint8_t *thresh, int bd) {
  int shift, k;
  __m256i thresh_v, limit_v, blimit_v;
  __m256i qp[4], mask, hev, qp0_out, qp1_out;

  assert(s != NULL && blimit != NULL && limit != NULL && thresh != NULL);
  assert(bd == 8 || bd == 10 || bd == 12);

  shift = bd - 8;
  thresh_v = _mm256_set1_epi16((int16_t)(*thresh << shift));
  limit_v = _mm256_set1_epi16((int16_t)(*limit << shift));
  blimit_v = _mm256_set1_epi16((int16_t)(*blimit << shift));

  for (k = 0; k < 4; ++k) {
    const __m128i p = _mm_loadu_si128((const __m128i *)(s - (k + 1) * pitch));
    const __m128i q = _mm_loadu_si128((const __m128i *)(s + k * pitch));
    qp[k] = pack_m128i_avx2(p, q);
  }

  highbd_filter_hev_mask_qp_avx2(qp, &thresh_v, &limit_v, &blimit_v, &mask,
                                 &hev);
  highbd_filter4_qp_avx2(qp, &mask, &hev, bd, &qp0_out, &qp1_out);

  _mm_storeu_si128((__m128i *)(s - 2 * pitch), _mm256_castsi256_si128(qp1_out));
  _mm_storeu_si128((__m128i *)(s - 1 * pitch), _mm256_castsi256_si128(qp0_out));
  _mm_storeu_si128((__m128i *)(s + 0 * pitch),
                   _mm256_extracti128_si256(qp0_out, 1));
  _mm_storeu_si128((__m128i *)(s + 1 * pitch),
                   _mm256_extracti128_si256(qp1_out, 1));
}

// 16-wide (dual) horizontal helpers
static INLINE void highbd_filter_hev_mask_16_avx2(
    const __m256i *p /*p[4]*/, const __m256i *q /*q[4]*/,
    const __m256i *thresh_v, const __m256i *limit_v, const __m256i *blimit_v,
    __m256i *const mask, __m256i *const hev) {
  const __m256i zero = _mm256_setzero_si256();
  const __m256i abs_p1p0 = highbd_abs_diff_avx2(p[1], p[0]);
  const __m256i abs_q1q0 = highbd_abs_diff_avx2(q[1], q[0]);
  const __m256i abs_p1p0_q1q0 = _mm256_max_epi16(abs_p1p0, abs_q1q0);
  const __m256i abs_p0q0 = highbd_abs_diff_avx2(p[0], q[0]);
  const __m256i abs_p1q1 = highbd_abs_diff_avx2(p[1], q[1]);
  const __m256i outer = _mm256_add_epi16(_mm256_add_epi16(abs_p0q0, abs_p0q0),
                                         _mm256_srli_epi16(abs_p1q1, 1));
  const __m256i mask_outer = _mm256_cmpgt_epi16(outer, *blimit_v);
  __m256i max_inner = _mm256_max_epi16(
      abs_p1p0_q1q0, _mm256_max_epi16(highbd_abs_diff_avx2(p[2], p[1]),
                                      highbd_abs_diff_avx2(q[2], q[1])));
  __m256i mask_inner;

  *hev = _mm256_cmpgt_epi16(abs_p1p0_q1q0, *thresh_v);

  max_inner = _mm256_max_epi16(
      max_inner, _mm256_max_epi16(highbd_abs_diff_avx2(p[3], p[2]),
                                  highbd_abs_diff_avx2(q[3], q[2])));
  mask_inner = _mm256_cmpgt_epi16(max_inner, *limit_v);

  *mask = _mm256_cmpeq_epi16(_mm256_or_si256(mask_outer, mask_inner), zero);
}

static INLINE void highbd_filter4_16_avx2(const __m256i *p /*p[2]*/,
                                          const __m256i *q /*q[2]*/,
                                          const __m256i *mask,
                                          const __m256i *hev, int bd,
                                          __m256i *const p_out /*p_out[2]*/,
                                          __m256i *const q_out /*q_out[2]*/) {
  const int shift = bd - 8;
  const __m256i zero = _mm256_setzero_si256();
  const __m256i one = _mm256_set1_epi16(1);
  const __m256i three = _mm256_set1_epi16(3);
  const __m256i four = _mm256_set1_epi16(4);
  const __m256i min_s = _mm256_set1_epi16((int16_t)(-(0x80 << shift)));
  const __m256i max_s = _mm256_set1_epi16((int16_t)((0x80 << shift) - 1));
  const __m256i max_pixel = _mm256_set1_epi16((int16_t)((1 << bd) - 1));
  const __m256i d = _mm256_sub_epi16(q[0], p[0]);
  __m256i filt =
      highbd_clamp_s16_avx2(_mm256_sub_epi16(p[1], q[1]), min_s, max_s);
  __m256i filter1, filter2, filt_outer;

  filt = _mm256_and_si256(filt, *hev);
  filt = _mm256_add_epi16(filt, _mm256_add_epi16(d, _mm256_add_epi16(d, d)));
  filt = _mm256_and_si256(highbd_clamp_s16_avx2(filt, min_s, max_s), *mask);

  filter1 = _mm256_srai_epi16(
      _mm256_min_epi16(_mm256_add_epi16(filt, four), max_s), 3);
  filter2 = _mm256_srai_epi16(
      _mm256_min_epi16(_mm256_add_epi16(filt, three), max_s), 3);

  q_out[0] =
      highbd_clamp_s16_avx2(_mm256_sub_epi16(q[0], filter1), zero, max_pixel);
  p_out[0] =
      highbd_clamp_s16_avx2(_mm256_add_epi16(p[0], filter2), zero, max_pixel);

  filt_outer = _mm256_andnot_si256(
      *hev, _mm256_srai_epi16(_mm256_add_epi16(filter1, one), 1));
  q_out[1] = highbd_clamp_s16_avx2(_mm256_sub_epi16(q[1], filt_outer), zero,
                                   max_pixel);
  p_out[1] = highbd_clamp_s16_avx2(_mm256_add_epi16(p[1], filt_outer), zero,
                                   max_pixel);
}

static INLINE __m256i highbd_flat_mask4_16_avx2(const __m256i *p /*p[4]*/,
                                                const __m256i *q /*q[4]*/,
                                                const __m256i *flat_thresh) {
  __m256i max_d =
      _mm256_max_epi16(_mm256_max_epi16(highbd_abs_diff_avx2(p[1], p[0]),
                                        highbd_abs_diff_avx2(q[1], q[0])),
                       _mm256_max_epi16(highbd_abs_diff_avx2(p[2], p[0]),
                                        highbd_abs_diff_avx2(q[2], q[0])));
  max_d = _mm256_max_epi16(max_d,
                           _mm256_max_epi16(highbd_abs_diff_avx2(p[3], p[0]),
                                            highbd_abs_diff_avx2(q[3], q[0])));
  return _mm256_cmpeq_epi16(_mm256_cmpgt_epi16(max_d, *flat_thresh),
                            _mm256_setzero_si256());
}

static INLINE __m256i highbd_flat_mask5_16_avx2(const __m256i *p /*p[8]*/,
                                                const __m256i *q /*q[8]*/,
                                                const __m256i *flat_thresh) {
  __m256i max_d =
      _mm256_max_epi16(_mm256_max_epi16(highbd_abs_diff_avx2(p[4], p[0]),
                                        highbd_abs_diff_avx2(q[4], q[0])),
                       _mm256_max_epi16(highbd_abs_diff_avx2(p[5], p[0]),
                                        highbd_abs_diff_avx2(q[5], q[0])));
  max_d = _mm256_max_epi16(
      max_d,
      _mm256_max_epi16(_mm256_max_epi16(highbd_abs_diff_avx2(p[6], p[0]),
                                        highbd_abs_diff_avx2(q[6], q[0])),
                       _mm256_max_epi16(highbd_abs_diff_avx2(p[7], p[0]),
                                        highbd_abs_diff_avx2(q[7], q[0]))));
  return _mm256_cmpeq_epi16(_mm256_cmpgt_epi16(max_d, *flat_thresh),
                            _mm256_setzero_si256());
}

// Returns the masked 7-tap flat mask (masked with outer/inner filter mask).
static INLINE __m256i highbd_filter8_16_avx2(
    const __m256i *p /*p[4]*/, const __m256i *q /*q[4]*/,
    const __m256i *thresh_v, const __m256i *limit_v, const __m256i *blimit_v,
    int bd, __m256i *const p_out /*p_out[3]*/,
    __m256i *const q_out /*q_out[3]*/) {
  const int shift = bd - 8;
  const __m256i flat_thresh = _mm256_set1_epi16((int16_t)(1 << shift));
  const __m256i four = _mm256_set1_epi16(4);
  const __m256i sum_p012 = _mm256_add_epi16(p[0], _mm256_add_epi16(p[1], p[2]));
  const __m256i sum_q012 = _mm256_add_epi16(q[0], _mm256_add_epi16(q[1], q[2]));
  const __m256i p3_x2 = _mm256_add_epi16(p[3], p[3]);
  const __m256i q3_x2 = _mm256_add_epi16(q[3], q[3]);
  __m256i mask, hev, p_f4[2], q_f4[2], flat, sum_p, sum_q;
  __m256i flat_p0, flat_q0, flat_p1, flat_q1, flat_p2, flat_q2;

  highbd_filter_hev_mask_16_avx2(p, q, thresh_v, limit_v, blimit_v, &mask,
                                 &hev);
  highbd_filter4_16_avx2(p, q, &mask, &hev, bd, p_f4, q_f4);

  flat = _mm256_and_si256(highbd_flat_mask4_16_avx2(p, q, &flat_thresh), mask);

  sum_p = _mm256_add_epi16(four, _mm256_add_epi16(sum_p012, sum_q012));
  sum_q = sum_p;

  flat_p0 = _mm256_srli_epi16(
      _mm256_add_epi16(sum_p, _mm256_add_epi16(p[3], p[0])), 3);
  flat_q0 = _mm256_srli_epi16(
      _mm256_add_epi16(sum_q, _mm256_add_epi16(q[3], q[0])), 3);

  sum_p = _mm256_sub_epi16(sum_p, q[2]);
  sum_q = _mm256_sub_epi16(sum_q, p[2]);
  flat_p1 = _mm256_srli_epi16(
      _mm256_add_epi16(sum_p, _mm256_add_epi16(p3_x2, p[1])), 3);
  flat_q1 = _mm256_srli_epi16(
      _mm256_add_epi16(sum_q, _mm256_add_epi16(q3_x2, q[1])), 3);

  sum_p = _mm256_sub_epi16(sum_p, q[1]);
  sum_q = _mm256_sub_epi16(sum_q, p[1]);
  flat_p2 = _mm256_srli_epi16(
      _mm256_add_epi16(sum_p,
                       _mm256_add_epi16(_mm256_add_epi16(p3_x2, p[3]), p[2])),
      3);
  flat_q2 = _mm256_srli_epi16(
      _mm256_add_epi16(sum_q,
                       _mm256_add_epi16(_mm256_add_epi16(q3_x2, q[3]), q[2])),
      3);

  p_out[0] = _mm256_blendv_epi8(p_f4[0], flat_p0, flat);
  p_out[1] = _mm256_blendv_epi8(p_f4[1], flat_p1, flat);
  p_out[2] = _mm256_blendv_epi8(p[2], flat_p2, flat);
  q_out[0] = _mm256_blendv_epi8(q_f4[0], flat_q0, flat);
  q_out[1] = _mm256_blendv_epi8(q_f4[1], flat_q1, flat);
  q_out[2] = _mm256_blendv_epi8(q[2], flat_q2, flat);
  return flat;
}

static INLINE void highbd_filter16_16_avx2(const __m256i *p /*p[8]*/,
                                           const __m256i *q /*q[8]*/,
                                           const __m256i *thresh_v,
                                           const __m256i *limit_v,
                                           const __m256i *blimit_v, int bd,
                                           __m256i *const p_out /*p_out[7]*/,
                                           __m256i *const q_out /*q_out[7]*/) {
  const int shift = bd - 8;
  const __m256i flat_thresh = _mm256_set1_epi16((int16_t)(1 << shift));
  const __m256i eight = _mm256_set1_epi16(8);
  const __m256i sum_p012 = _mm256_add_epi16(p[0], _mm256_add_epi16(p[1], p[2]));
  const __m256i sum_q012 = _mm256_add_epi16(q[0], _mm256_add_epi16(q[1], q[2]));
  const __m256i sum_p3456 = _mm256_add_epi16(_mm256_add_epi16(p[3], p[4]),
                                             _mm256_add_epi16(p[5], p[6]));
  const __m256i sum_q3456 = _mm256_add_epi16(_mm256_add_epi16(q[3], q[4]),
                                             _mm256_add_epi16(q[5], q[6]));
  const __m256i flat = highbd_filter8_16_avx2(p, q, thresh_v, limit_v, blimit_v,
                                              bd, p_out, q_out);
  const __m256i flat2 =
      _mm256_and_si256(highbd_flat_mask5_16_avx2(p, q, &flat_thresh), flat);
  __m256i sp15, sq15;
  int k;

  // For bd <= 12 ([0, 4095]), the 15-tap sum peaks at 16 * 4095 + 8 = 65528 <=
  // UINT16_MAX (exceeding INT16_MAX), so correctness relies on modular 16-bit
  // add/sub and unsigned _mm256_srli_epi16(..., 4).
  sp15 = _mm256_add_epi16(
      eight, _mm256_add_epi16(_mm256_add_epi16(sum_p012, sum_p3456),
                              _mm256_add_epi16(sum_q012, sum_q3456)));
  sq15 = _mm256_add_epi16(sp15, q[7]);
  sp15 = _mm256_add_epi16(sp15, p[7]);

  for (k = 0; k < 7; ++k) {
    const __m256i f8_p = (k < 3) ? p_out[k] : p[k];
    const __m256i f8_q = (k < 3) ? q_out[k] : q[k];
    const __m256i f15_p = _mm256_srli_epi16(_mm256_add_epi16(sp15, p[k]), 4);
    const __m256i f15_q = _mm256_srli_epi16(_mm256_add_epi16(sq15, q[k]), 4);
    p_out[k] = _mm256_blendv_epi8(f8_p, f15_p, flat2);
    q_out[k] = _mm256_blendv_epi8(f8_q, f15_q, flat2);
    if (k < 6) {
      sp15 = _mm256_add_epi16(_mm256_sub_epi16(sp15, q[6 - k]), p[7]);
      sq15 = _mm256_add_epi16(_mm256_sub_epi16(sq15, p[6 - k]), q[7]);
    }
  }
}

static INLINE void highbd_lpf_horizontal_16_dual_impl(uint16_t *s, int pitch,
                                                      const uint8_t *blimit,
                                                      const uint8_t *limit,
                                                      const uint8_t *thresh,
                                                      int bd) {
  int shift, k;
  __m256i thresh_v, limit_v, blimit_v;
  __m256i p[8], q[8], p_out[7], q_out[7];

  assert(s != NULL && blimit != NULL && limit != NULL && thresh != NULL);
  assert(bd == 8 || bd == 10 || bd == 12);

  shift = bd - 8;
  thresh_v = _mm256_set1_epi16((int16_t)(*thresh << shift));
  limit_v = _mm256_set1_epi16((int16_t)(*limit << shift));
  blimit_v = _mm256_set1_epi16((int16_t)(*blimit << shift));

  for (k = 0; k < 8; ++k) {
    p[k] = _mm256_loadu_si256((const __m256i *)(s - (k + 1) * pitch));
    q[k] = _mm256_loadu_si256((const __m256i *)(s + k * pitch));
  }

  highbd_filter16_16_avx2(p, q, &thresh_v, &limit_v, &blimit_v, bd, p_out,
                          q_out);

  for (k = 0; k < 7; ++k) {
    _mm256_storeu_si256((__m256i *)(s - (k + 1) * pitch), p_out[k]);
    _mm256_storeu_si256((__m256i *)(s + k * pitch), q_out[k]);
  }
}

void vpx_highbd_lpf_horizontal_16_dual_avx2(uint16_t *s, int pitch,
                                            const uint8_t *blimit,
                                            const uint8_t *limit,
                                            const uint8_t *thresh, int bd) {
  highbd_lpf_horizontal_16_dual_impl(s, pitch, blimit, limit, thresh, bd);
}

void vpx_highbd_lpf_horizontal_8_dual_avx2(
    uint16_t *s, int pitch, const uint8_t *blimit0, const uint8_t *limit0,
    const uint8_t *thresh0, const uint8_t *blimit1, const uint8_t *limit1,
    const uint8_t *thresh1, int bd) {
  int shift, k;
  __m256i thresh_v, limit_v, blimit_v;
  __m256i p[4], q[4], p_out[3], q_out[3];

  assert(s != NULL && blimit0 != NULL && limit0 != NULL && thresh0 != NULL);
  assert(blimit1 != NULL && limit1 != NULL && thresh1 != NULL);
  assert(bd == 8 || bd == 10 || bd == 12);

  shift = bd - 8;
  thresh_v = highbd_pack_thresh_avx2(thresh0, thresh1, shift);
  limit_v = highbd_pack_thresh_avx2(limit0, limit1, shift);
  blimit_v = highbd_pack_thresh_avx2(blimit0, blimit1, shift);

  for (k = 0; k < 4; ++k) {
    p[k] = _mm256_loadu_si256((const __m256i *)(s - (k + 1) * pitch));
    q[k] = _mm256_loadu_si256((const __m256i *)(s + k * pitch));
  }

  highbd_filter8_16_avx2(p, q, &thresh_v, &limit_v, &blimit_v, bd, p_out,
                         q_out);

  for (k = 0; k < 3; ++k) {
    _mm256_storeu_si256((__m256i *)(s - (k + 1) * pitch), p_out[k]);
    _mm256_storeu_si256((__m256i *)(s + k * pitch), q_out[k]);
  }
}

void vpx_highbd_lpf_horizontal_4_dual_avx2(
    uint16_t *s, int pitch, const uint8_t *blimit0, const uint8_t *limit0,
    const uint8_t *thresh0, const uint8_t *blimit1, const uint8_t *limit1,
    const uint8_t *thresh1, int bd) {
  int shift, k;
  __m256i thresh_v, limit_v, blimit_v;
  __m256i p[4], q[4], mask, hev, p_out[2], q_out[2];

  assert(s != NULL && blimit0 != NULL && limit0 != NULL && thresh0 != NULL);
  assert(blimit1 != NULL && limit1 != NULL && thresh1 != NULL);
  assert(bd == 8 || bd == 10 || bd == 12);

  shift = bd - 8;
  thresh_v = highbd_pack_thresh_avx2(thresh0, thresh1, shift);
  limit_v = highbd_pack_thresh_avx2(limit0, limit1, shift);
  blimit_v = highbd_pack_thresh_avx2(blimit0, blimit1, shift);

  for (k = 0; k < 4; ++k) {
    p[k] = _mm256_loadu_si256((const __m256i *)(s - (k + 1) * pitch));
    q[k] = _mm256_loadu_si256((const __m256i *)(s + k * pitch));
  }

  highbd_filter_hev_mask_16_avx2(p, q, &thresh_v, &limit_v, &blimit_v, &mask,
                                 &hev);
  highbd_filter4_16_avx2(p, q, &mask, &hev, bd, p_out, q_out);

  _mm256_storeu_si256((__m256i *)(s - 2 * pitch), p_out[1]);
  _mm256_storeu_si256((__m256i *)(s - 1 * pitch), p_out[0]);
  _mm256_storeu_si256((__m256i *)(s + 0 * pitch), q_out[0]);
  _mm256_storeu_si256((__m256i *)(s + 1 * pitch), q_out[1]);
}

// Transposes an 8x8 block of uint16_t at (s - 4) into qp[0..3] = [p_k, q_k].
static INLINE void highbd_transpose_8x8_to_qp_avx2(
    const uint16_t *s, int pitch, __m256i *const qp /*qp[4]*/) {
  const __m256i y0 =
      pack_m128i_avx2(_mm_loadu_si128((const __m128i *)(s + 0 * pitch - 4)),
                      _mm_loadu_si128((const __m128i *)(s + 4 * pitch - 4)));
  const __m256i y1 =
      pack_m128i_avx2(_mm_loadu_si128((const __m128i *)(s + 1 * pitch - 4)),
                      _mm_loadu_si128((const __m128i *)(s + 5 * pitch - 4)));
  const __m256i y2 =
      pack_m128i_avx2(_mm_loadu_si128((const __m128i *)(s + 2 * pitch - 4)),
                      _mm_loadu_si128((const __m128i *)(s + 6 * pitch - 4)));
  const __m256i y3 =
      pack_m128i_avx2(_mm_loadu_si128((const __m128i *)(s + 3 * pitch - 4)),
                      _mm_loadu_si128((const __m128i *)(s + 7 * pitch - 4)));

  const __m256i a0 = _mm256_unpacklo_epi16(y0, y1);
  const __m256i a1 = _mm256_unpackhi_epi16(y0, y1);
  const __m256i a2 = _mm256_unpacklo_epi16(y2, y3);
  const __m256i a3 = _mm256_unpackhi_epi16(y2, y3);

  const __m256i b0 = _mm256_unpacklo_epi32(a0, a2);  // p3, p2
  const __m256i b1 = _mm256_unpackhi_epi32(a0, a2);  // p1, p0
  const __m256i b2 = _mm256_unpacklo_epi32(a1, a3);  // q0, q1
  const __m256i b3 = _mm256_unpackhi_epi32(a1, a3);  // q2, q3

  const __m256i b2_sw = _mm256_shuffle_epi32(b2, 0x4E);  // q1, q0
  const __m256i b3_sw = _mm256_shuffle_epi32(b3, 0x4E);  // q3, q2

  qp[3] = _mm256_permute4x64_epi64(_mm256_unpacklo_epi64(b0, b3_sw), 0xD8);
  qp[2] = _mm256_permute4x64_epi64(_mm256_unpackhi_epi64(b0, b3_sw), 0xD8);
  qp[1] = _mm256_permute4x64_epi64(_mm256_unpacklo_epi64(b1, b2_sw), 0xD8);
  qp[0] = _mm256_permute4x64_epi64(_mm256_unpackhi_epi64(b1, b2_sw), 0xD8);
}

// Transposes qp[0..1] (p1, p0, q0, q1) back to 8 rows x 4 uint16_t at (s - 2).
static INLINE void highbd_transpose_qp_8x4_back_avx2(
    const __m256i *qp /*qp[2]*/, uint16_t *s, int pitch) {
  const __m128i p0 = _mm256_castsi256_si128(qp[0]);
  const __m128i q0 = _mm256_extracti128_si256(qp[0], 1);
  const __m128i p1 = _mm256_castsi256_si128(qp[1]);
  const __m128i q1 = _mm256_extracti128_si256(qp[1], 1);

  const __m128i a0 = _mm_unpacklo_epi16(p1, p0);
  const __m128i a1 = _mm_unpacklo_epi16(q0, q1);
  const __m128i a2 = _mm_unpackhi_epi16(p1, p0);
  const __m128i a3 = _mm_unpackhi_epi16(q0, q1);

  const __m128i r01 = _mm_unpacklo_epi32(a0, a1);
  const __m128i r23 = _mm_unpackhi_epi32(a0, a1);
  const __m128i r45 = _mm_unpacklo_epi32(a2, a3);
  const __m128i r67 = _mm_unpackhi_epi32(a2, a3);

  _mm_storel_epi64((__m128i *)(s + 0 * pitch - 2), r01);
  _mm_storel_epi64((__m128i *)(s + 1 * pitch - 2), _mm_srli_si128(r01, 8));
  _mm_storel_epi64((__m128i *)(s + 2 * pitch - 2), r23);
  _mm_storel_epi64((__m128i *)(s + 3 * pitch - 2), _mm_srli_si128(r23, 8));
  _mm_storel_epi64((__m128i *)(s + 4 * pitch - 2), r45);
  _mm_storel_epi64((__m128i *)(s + 5 * pitch - 2), _mm_srli_si128(r45, 8));
  _mm_storel_epi64((__m128i *)(s + 6 * pitch - 2), r67);
  _mm_storel_epi64((__m128i *)(s + 7 * pitch - 2), _mm_srli_si128(r67, 8));
}

// Transposes qp[0..3] (p3..p0, q0..q3) back to 8 rows x 8 uint16_t at (s - 4).
static INLINE void highbd_transpose_qp_8x8_back_avx2(
    const __m256i *qp /*qp[4]*/, uint16_t *s, int pitch) {
  const __m256i m0 = _mm256_permute2x128_si256(qp[3], qp[0], 0x30);  // [p3, q0]
  const __m256i m1 = _mm256_permute2x128_si256(qp[2], qp[1], 0x30);  // [p2, q1]
  const __m256i m2 = _mm256_permute2x128_si256(qp[1], qp[2], 0x30);  // [p1, q2]
  const __m256i m3 = _mm256_permute2x128_si256(qp[0], qp[3], 0x30);  // [p0, q3]

  const __m256i a0 = _mm256_unpacklo_epi16(m0, m1);
  const __m256i a1 = _mm256_unpacklo_epi16(m2, m3);
  const __m256i a2 = _mm256_unpackhi_epi16(m0, m1);
  const __m256i a3 = _mm256_unpackhi_epi16(m2, m3);

  const __m256i r01 =
      _mm256_permute4x64_epi64(_mm256_unpacklo_epi32(a0, a1), 0xD8);
  const __m256i r23 =
      _mm256_permute4x64_epi64(_mm256_unpackhi_epi32(a0, a1), 0xD8);
  const __m256i r45 =
      _mm256_permute4x64_epi64(_mm256_unpacklo_epi32(a2, a3), 0xD8);
  const __m256i r67 =
      _mm256_permute4x64_epi64(_mm256_unpackhi_epi32(a2, a3), 0xD8);

  _mm_storeu_si128((__m128i *)(s + 0 * pitch - 4), _mm256_castsi256_si128(r01));
  _mm_storeu_si128((__m128i *)(s + 1 * pitch - 4),
                   _mm256_extracti128_si256(r01, 1));
  _mm_storeu_si128((__m128i *)(s + 2 * pitch - 4), _mm256_castsi256_si128(r23));
  _mm_storeu_si128((__m128i *)(s + 3 * pitch - 4),
                   _mm256_extracti128_si256(r23, 1));
  _mm_storeu_si128((__m128i *)(s + 4 * pitch - 4), _mm256_castsi256_si128(r45));
  _mm_storeu_si128((__m128i *)(s + 5 * pitch - 4),
                   _mm256_extracti128_si256(r45, 1));
  _mm_storeu_si128((__m128i *)(s + 6 * pitch - 4), _mm256_castsi256_si128(r67));
  _mm_storeu_si128((__m128i *)(s + 7 * pitch - 4),
                   _mm256_extracti128_si256(r67, 1));
}

void vpx_highbd_lpf_vertical_4_avx2(uint16_t *s, int pitch,
                                    const uint8_t *blimit, const uint8_t *limit,
                                    const uint8_t *thresh, int bd) {
  int shift;
  __m256i thresh_v, limit_v, blimit_v;
  __m256i qp[4], mask, hev, qp_out[2];

  assert(s != NULL && blimit != NULL && limit != NULL && thresh != NULL);
  assert(bd == 8 || bd == 10 || bd == 12);

  shift = bd - 8;
  thresh_v = _mm256_set1_epi16((int16_t)(*thresh << shift));
  limit_v = _mm256_set1_epi16((int16_t)(*limit << shift));
  blimit_v = _mm256_set1_epi16((int16_t)(*blimit << shift));

  highbd_transpose_8x8_to_qp_avx2(s, pitch, qp);
  highbd_filter_hev_mask_qp_avx2(qp, &thresh_v, &limit_v, &blimit_v, &mask,
                                 &hev);
  highbd_filter4_qp_avx2(qp, &mask, &hev, bd, &qp_out[0], &qp_out[1]);
  highbd_transpose_qp_8x4_back_avx2(qp_out, s, pitch);
}

void vpx_highbd_lpf_vertical_8_avx2(uint16_t *s, int pitch,
                                    const uint8_t *blimit, const uint8_t *limit,
                                    const uint8_t *thresh, int bd) {
  int shift;
  __m256i thresh_v, limit_v, blimit_v;
  __m256i qp[4], qp_out[4];

  assert(s != NULL && blimit != NULL && limit != NULL && thresh != NULL);
  assert(bd == 8 || bd == 10 || bd == 12);

  shift = bd - 8;
  thresh_v = _mm256_set1_epi16((int16_t)(*thresh << shift));
  limit_v = _mm256_set1_epi16((int16_t)(*limit << shift));
  blimit_v = _mm256_set1_epi16((int16_t)(*blimit << shift));

  highbd_transpose_8x8_to_qp_avx2(s, pitch, qp);
  highbd_filter8_qp_avx2(qp, &thresh_v, &limit_v, &blimit_v, bd, qp_out);
  qp_out[3] = qp[3];
  highbd_transpose_qp_8x8_back_avx2(qp_out, s, pitch);
}

// In-lane 8x8 transpose of 16-bit elements across each 128-bit lane.
static INLINE void highbd_transpose_8x8_in_lane_avx2(const __m256i *in,
                                                     __m256i *const out) {
  const __m256i a0 = _mm256_unpacklo_epi16(in[0], in[1]);
  const __m256i a1 = _mm256_unpacklo_epi16(in[2], in[3]);
  const __m256i a2 = _mm256_unpacklo_epi16(in[4], in[5]);
  const __m256i a3 = _mm256_unpacklo_epi16(in[6], in[7]);
  const __m256i a4 = _mm256_unpackhi_epi16(in[0], in[1]);
  const __m256i a5 = _mm256_unpackhi_epi16(in[2], in[3]);
  const __m256i a6 = _mm256_unpackhi_epi16(in[4], in[5]);
  const __m256i a7 = _mm256_unpackhi_epi16(in[6], in[7]);

  const __m256i b0 = _mm256_unpacklo_epi32(a0, a1);
  const __m256i b1 = _mm256_unpacklo_epi32(a2, a3);
  const __m256i b2 = _mm256_unpackhi_epi32(a0, a1);
  const __m256i b3 = _mm256_unpackhi_epi32(a2, a3);
  const __m256i b4 = _mm256_unpacklo_epi32(a4, a5);
  const __m256i b5 = _mm256_unpacklo_epi32(a6, a7);
  const __m256i b6 = _mm256_unpackhi_epi32(a4, a5);
  const __m256i b7 = _mm256_unpackhi_epi32(a6, a7);

  out[0] = _mm256_unpacklo_epi64(b0, b1);
  out[1] = _mm256_unpackhi_epi64(b0, b1);
  out[2] = _mm256_unpacklo_epi64(b2, b3);
  out[3] = _mm256_unpackhi_epi64(b2, b3);
  out[4] = _mm256_unpacklo_epi64(b4, b5);
  out[5] = _mm256_unpackhi_epi64(b4, b5);
  out[6] = _mm256_unpacklo_epi64(b6, b7);
  out[7] = _mm256_unpackhi_epi64(b6, b7);
}

// Transposes 16 rows x 8 uint16_t at (s - 4) into p[0..3], q[0..3].
static INLINE void highbd_transpose_16x8_avx2(const uint16_t *s, int pitch,
                                              __m256i *const p /*p[4]*/,
                                              __m256i *const q /*q[4]*/) {
  __m256i y[8], out[8];
  int r;

  for (r = 0; r < 8; ++r) {
    y[r] = pack_m128i_avx2(
        _mm_loadu_si128((const __m128i *)(s + r * pitch - 4)),
        _mm_loadu_si128((const __m128i *)(s + (r + 8) * pitch - 4)));
  }

  highbd_transpose_8x8_in_lane_avx2(y, out);

  p[3] = out[0];
  p[2] = out[1];
  p[1] = out[2];
  p[0] = out[3];
  q[0] = out[4];
  q[1] = out[5];
  q[2] = out[6];
  q[3] = out[7];
}

// Transposes p[0..3], q[0..3] back to 16 rows x 8 uint16_t at (s - 4).
static INLINE void highbd_transpose_16x8_back_avx2(const __m256i *p /*p[4]*/,
                                                   const __m256i *q /*q[4]*/,
                                                   uint16_t *s, int pitch) {
  __m256i in[8], rows[8];
  int r;

  in[0] = p[3];
  in[1] = p[2];
  in[2] = p[1];
  in[3] = p[0];
  in[4] = q[0];
  in[5] = q[1];
  in[6] = q[2];
  in[7] = q[3];
  highbd_transpose_8x8_in_lane_avx2(in, rows);

  for (r = 0; r < 8; ++r) {
    _mm_storeu_si128((__m128i *)(s + r * pitch - 4),
                     _mm256_castsi256_si128(rows[r]));
    _mm_storeu_si128((__m128i *)(s + (r + 8) * pitch - 4),
                     _mm256_extracti128_si256(rows[r], 1));
  }
}

void vpx_highbd_lpf_vertical_4_dual_avx2(
    uint16_t *s, int pitch, const uint8_t *blimit0, const uint8_t *limit0,
    const uint8_t *thresh0, const uint8_t *blimit1, const uint8_t *limit1,
    const uint8_t *thresh1, int bd) {
  int shift;
  __m256i thresh_v, limit_v, blimit_v;
  __m256i p[4], q[4], mask, hev, p_out[2], q_out[2];
  __m256i a0, a1, a2, a3, r01_89, r23_ab, r45_cd, r67_ef;
  __m128i r01, r89, r23, rab, r45, rcd, r67, ref;

  assert(s != NULL && blimit0 != NULL && limit0 != NULL && thresh0 != NULL);
  assert(blimit1 != NULL && limit1 != NULL && thresh1 != NULL);
  assert(bd == 8 || bd == 10 || bd == 12);

  shift = bd - 8;
  thresh_v = highbd_pack_thresh_avx2(thresh0, thresh1, shift);
  limit_v = highbd_pack_thresh_avx2(limit0, limit1, shift);
  blimit_v = highbd_pack_thresh_avx2(blimit0, blimit1, shift);

  highbd_transpose_16x8_avx2(s, pitch, p, q);
  highbd_filter_hev_mask_16_avx2(p, q, &thresh_v, &limit_v, &blimit_v, &mask,
                                 &hev);
  highbd_filter4_16_avx2(p, q, &mask, &hev, bd, p_out, q_out);

  // Transpose only the 4 modified columns p1, p0, q0, q1 back to (s - 2).
  a0 = _mm256_unpacklo_epi16(p_out[1], p_out[0]);
  a1 = _mm256_unpacklo_epi16(q_out[0], q_out[1]);
  a2 = _mm256_unpackhi_epi16(p_out[1], p_out[0]);
  a3 = _mm256_unpackhi_epi16(q_out[0], q_out[1]);

  r01_89 = _mm256_unpacklo_epi32(a0, a1);
  r23_ab = _mm256_unpackhi_epi32(a0, a1);
  r45_cd = _mm256_unpacklo_epi32(a2, a3);
  r67_ef = _mm256_unpackhi_epi32(a2, a3);

  r01 = _mm256_castsi256_si128(r01_89);
  r89 = _mm256_extracti128_si256(r01_89, 1);
  r23 = _mm256_castsi256_si128(r23_ab);
  rab = _mm256_extracti128_si256(r23_ab, 1);
  r45 = _mm256_castsi256_si128(r45_cd);
  rcd = _mm256_extracti128_si256(r45_cd, 1);
  r67 = _mm256_castsi256_si128(r67_ef);
  ref = _mm256_extracti128_si256(r67_ef, 1);

  _mm_storel_epi64((__m128i *)(s + 0 * pitch - 2), r01);
  _mm_storel_epi64((__m128i *)(s + 1 * pitch - 2), _mm_srli_si128(r01, 8));
  _mm_storel_epi64((__m128i *)(s + 2 * pitch - 2), r23);
  _mm_storel_epi64((__m128i *)(s + 3 * pitch - 2), _mm_srli_si128(r23, 8));
  _mm_storel_epi64((__m128i *)(s + 4 * pitch - 2), r45);
  _mm_storel_epi64((__m128i *)(s + 5 * pitch - 2), _mm_srli_si128(r45, 8));
  _mm_storel_epi64((__m128i *)(s + 6 * pitch - 2), r67);
  _mm_storel_epi64((__m128i *)(s + 7 * pitch - 2), _mm_srli_si128(r67, 8));

  _mm_storel_epi64((__m128i *)(s + 8 * pitch - 2), r89);
  _mm_storel_epi64((__m128i *)(s + 9 * pitch - 2), _mm_srli_si128(r89, 8));
  _mm_storel_epi64((__m128i *)(s + 10 * pitch - 2), rab);
  _mm_storel_epi64((__m128i *)(s + 11 * pitch - 2), _mm_srli_si128(rab, 8));
  _mm_storel_epi64((__m128i *)(s + 12 * pitch - 2), rcd);
  _mm_storel_epi64((__m128i *)(s + 13 * pitch - 2), _mm_srli_si128(rcd, 8));
  _mm_storel_epi64((__m128i *)(s + 14 * pitch - 2), ref);
  _mm_storel_epi64((__m128i *)(s + 15 * pitch - 2), _mm_srli_si128(ref, 8));
}

void vpx_highbd_lpf_vertical_8_dual_avx2(
    uint16_t *s, int pitch, const uint8_t *blimit0, const uint8_t *limit0,
    const uint8_t *thresh0, const uint8_t *blimit1, const uint8_t *limit1,
    const uint8_t *thresh1, int bd) {
  int shift;
  __m256i thresh_v, limit_v, blimit_v;
  __m256i p[4], q[4], p_out[4], q_out[4];

  assert(s != NULL && blimit0 != NULL && limit0 != NULL && thresh0 != NULL);
  assert(blimit1 != NULL && limit1 != NULL && thresh1 != NULL);
  assert(bd == 8 || bd == 10 || bd == 12);

  shift = bd - 8;
  thresh_v = highbd_pack_thresh_avx2(thresh0, thresh1, shift);
  limit_v = highbd_pack_thresh_avx2(limit0, limit1, shift);
  blimit_v = highbd_pack_thresh_avx2(blimit0, blimit1, shift);

  highbd_transpose_16x8_avx2(s, pitch, p, q);
  highbd_filter8_16_avx2(p, q, &thresh_v, &limit_v, &blimit_v, bd, p_out,
                         q_out);
  p_out[3] = p[3];
  q_out[3] = q[3];
  highbd_transpose_16x8_back_avx2(p_out, q_out, s, pitch);
}

void vpx_highbd_lpf_vertical_16_avx2(uint16_t *s, int pitch,
                                     const uint8_t *blimit,
                                     const uint8_t *limit,
                                     const uint8_t *thresh, int bd) {
  int shift, i;
  __m256i thresh_v, limit_v, blimit_v;
  __m256i r[8], c[8], d[8], qp[8], qp_out[7];

  assert(s != NULL && blimit != NULL && limit != NULL && thresh != NULL);
  assert(bd == 8 || bd == 10 || bd == 12);

  shift = bd - 8;
  thresh_v = _mm256_set1_epi16((int16_t)(*thresh << shift));
  limit_v = _mm256_set1_epi16((int16_t)(*limit << shift));
  blimit_v = _mm256_set1_epi16((int16_t)(*blimit << shift));

  for (i = 0; i < 8; ++i) {
    r[i] = _mm256_loadu_si256((const __m256i *)(s + i * pitch - 8));
  }

  // Transpose 8x16 (in-lane 8x8 on lo=[p7..p0] and hi=[q0..q7]).
  highbd_transpose_8x8_in_lane_avx2(r, c);

  for (i = 0; i < 8; ++i) {
    qp[7 - i] = _mm256_permute2x128_si256(c[i], c[7 - i], 0x30);
  }

  highbd_filter16_qp_avx2(qp, &thresh_v, &limit_v, &blimit_v, bd, qp_out);

  // Re-pair [p7, q0], [p6, q1], ..., [p0, q7] for transpose back.
  d[0] = _mm256_permute2x128_si256(qp[7], qp_out[0], 0x30);
  for (i = 1; i < 7; ++i) {
    d[i] = _mm256_permute2x128_si256(qp_out[7 - i], qp_out[i], 0x30);
  }
  d[7] = _mm256_permute2x128_si256(qp_out[0], qp[7], 0x30);

  highbd_transpose_8x8_in_lane_avx2(d, r);

  for (i = 0; i < 8; ++i) {
    _mm256_storeu_si256((__m256i *)(s + i * pitch - 8), r[i]);
  }
}

void vpx_highbd_lpf_vertical_16_dual_avx2(uint16_t *s, int pitch,
                                          const uint8_t *blimit,
                                          const uint8_t *limit,
                                          const uint8_t *thresh, int bd) {
  DECLARE_ALIGNED(32, uint16_t, t_dst[16 * 16]);
  __m256i p[4], q[4];

  assert(s != NULL && blimit != NULL && limit != NULL && thresh != NULL);
  assert(bd == 8 || bd == 10 || bd == 12);

  // Transpose left 16x8 (p7..p0) to t_dst[0..7] (stride 16)
  highbd_transpose_16x8_avx2(s - 4, pitch, p, q);
  _mm256_store_si256((__m256i *)(t_dst + 0 * 16), p[3]);
  _mm256_store_si256((__m256i *)(t_dst + 1 * 16), p[2]);
  _mm256_store_si256((__m256i *)(t_dst + 2 * 16), p[1]);
  _mm256_store_si256((__m256i *)(t_dst + 3 * 16), p[0]);
  _mm256_store_si256((__m256i *)(t_dst + 4 * 16), q[0]);
  _mm256_store_si256((__m256i *)(t_dst + 5 * 16), q[1]);
  _mm256_store_si256((__m256i *)(t_dst + 6 * 16), q[2]);
  _mm256_store_si256((__m256i *)(t_dst + 7 * 16), q[3]);

  // Transpose right 16x8 (q0..q7) to t_dst[8..15] (stride 16)
  highbd_transpose_16x8_avx2(s + 4, pitch, p, q);
  _mm256_store_si256((__m256i *)(t_dst + 8 * 16), p[3]);
  _mm256_store_si256((__m256i *)(t_dst + 9 * 16), p[2]);
  _mm256_store_si256((__m256i *)(t_dst + 10 * 16), p[1]);
  _mm256_store_si256((__m256i *)(t_dst + 11 * 16), p[0]);
  _mm256_store_si256((__m256i *)(t_dst + 12 * 16), q[0]);
  _mm256_store_si256((__m256i *)(t_dst + 13 * 16), q[1]);
  _mm256_store_si256((__m256i *)(t_dst + 14 * 16), q[2]);
  _mm256_store_si256((__m256i *)(t_dst + 15 * 16), q[3]);

  highbd_lpf_horizontal_16_dual_impl(t_dst + 8 * 16, 16, blimit, limit, thresh,
                                     bd);

  // Transpose back
  p[3] = _mm256_load_si256((const __m256i *)(t_dst + 0 * 16));
  p[2] = _mm256_load_si256((const __m256i *)(t_dst + 1 * 16));
  p[1] = _mm256_load_si256((const __m256i *)(t_dst + 2 * 16));
  p[0] = _mm256_load_si256((const __m256i *)(t_dst + 3 * 16));
  q[0] = _mm256_load_si256((const __m256i *)(t_dst + 4 * 16));
  q[1] = _mm256_load_si256((const __m256i *)(t_dst + 5 * 16));
  q[2] = _mm256_load_si256((const __m256i *)(t_dst + 6 * 16));
  q[3] = _mm256_load_si256((const __m256i *)(t_dst + 7 * 16));
  highbd_transpose_16x8_back_avx2(p, q, s - 4, pitch);

  p[3] = _mm256_load_si256((const __m256i *)(t_dst + 8 * 16));
  p[2] = _mm256_load_si256((const __m256i *)(t_dst + 9 * 16));
  p[1] = _mm256_load_si256((const __m256i *)(t_dst + 10 * 16));
  p[0] = _mm256_load_si256((const __m256i *)(t_dst + 11 * 16));
  q[0] = _mm256_load_si256((const __m256i *)(t_dst + 12 * 16));
  q[1] = _mm256_load_si256((const __m256i *)(t_dst + 13 * 16));
  q[2] = _mm256_load_si256((const __m256i *)(t_dst + 14 * 16));
  q[3] = _mm256_load_si256((const __m256i *)(t_dst + 15 * 16));
  highbd_transpose_16x8_back_avx2(p, q, s + 4, pitch);
}

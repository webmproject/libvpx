/*
 *  Copyright (c) 2010 The WebM project authors. All Rights Reserved.
 *
 *  Use of this source code is governed by a BSD-style license
 *  that can be found in the LICENSE file in the root of the source
 *  tree. An additional intellectual property rights grant can be found
 *  in the file PATENTS.  All contributing project authors may
 *  be found in the AUTHORS file in the root of the source tree.
 */

#include <assert.h>
#include <immintrin.h> /* AVX2 */

#include "./vpx_dsp_rtcd.h"
#include "vpx_ports/mem.h"

void vpx_lpf_horizontal_16_avx2(unsigned char *s, int pitch,
                                const unsigned char *blimit,
                                const unsigned char *limit,
                                const unsigned char *thresh) {
  __m128i mask, hev, flat, flat2;
  const __m128i zero = _mm_setzero_si128();
  const __m128i one = _mm_set1_epi8(1);
  __m128i q7p7, q6p6, q5p5, q4p4, q3p3, q2p2, q1p1, q0p0, p0q0, p1q1;
  __m128i abs_p1p0;

  const __m128i thresh_v =
      _mm_broadcastb_epi8(_mm_cvtsi32_si128((int)thresh[0]));
  const __m128i limit_v = _mm_broadcastb_epi8(_mm_cvtsi32_si128((int)limit[0]));
  const __m128i blimit_v =
      _mm_broadcastb_epi8(_mm_cvtsi32_si128((int)blimit[0]));

  q4p4 = _mm_loadl_epi64((__m128i *)(s - 5 * pitch));
  q4p4 = _mm_castps_si128(
      _mm_loadh_pi(_mm_castsi128_ps(q4p4), (__m64 *)(s + 4 * pitch)));
  q3p3 = _mm_loadl_epi64((__m128i *)(s - 4 * pitch));
  q3p3 = _mm_castps_si128(
      _mm_loadh_pi(_mm_castsi128_ps(q3p3), (__m64 *)(s + 3 * pitch)));
  q2p2 = _mm_loadl_epi64((__m128i *)(s - 3 * pitch));
  q2p2 = _mm_castps_si128(
      _mm_loadh_pi(_mm_castsi128_ps(q2p2), (__m64 *)(s + 2 * pitch)));
  q1p1 = _mm_loadl_epi64((__m128i *)(s - 2 * pitch));
  q1p1 = _mm_castps_si128(
      _mm_loadh_pi(_mm_castsi128_ps(q1p1), (__m64 *)(s + 1 * pitch)));
  p1q1 = _mm_shuffle_epi32(q1p1, 78);
  q0p0 = _mm_loadl_epi64((__m128i *)(s - 1 * pitch));
  q0p0 = _mm_castps_si128(
      _mm_loadh_pi(_mm_castsi128_ps(q0p0), (__m64 *)(s - 0 * pitch)));
  p0q0 = _mm_shuffle_epi32(q0p0, 78);

  {
    __m128i abs_p1q1, abs_p0q0, abs_q1q0, fe, ff, work;
    abs_p1p0 =
        _mm_or_si128(_mm_subs_epu8(q1p1, q0p0), _mm_subs_epu8(q0p0, q1p1));
    abs_q1q0 = _mm_srli_si128(abs_p1p0, 8);
    fe = _mm_set1_epi8((int8_t)0xfe);
    ff = _mm_cmpeq_epi8(abs_p1p0, abs_p1p0);
    abs_p0q0 =
        _mm_or_si128(_mm_subs_epu8(q0p0, p0q0), _mm_subs_epu8(p0q0, q0p0));
    abs_p1q1 =
        _mm_or_si128(_mm_subs_epu8(q1p1, p1q1), _mm_subs_epu8(p1q1, q1p1));
    flat = _mm_max_epu8(abs_p1p0, abs_q1q0);
    hev = _mm_subs_epu8(flat, thresh_v);
    hev = _mm_xor_si128(_mm_cmpeq_epi8(hev, zero), ff);

    abs_p0q0 = _mm_adds_epu8(abs_p0q0, abs_p0q0);
    abs_p1q1 = _mm_srli_epi16(_mm_and_si128(abs_p1q1, fe), 1);
    mask = _mm_subs_epu8(_mm_adds_epu8(abs_p0q0, abs_p1q1), blimit_v);
    mask = _mm_xor_si128(_mm_cmpeq_epi8(mask, zero), ff);
    // mask |= (abs(p0 - q0) * 2 + abs(p1 - q1) / 2  > blimit) * -1;
    mask = _mm_max_epu8(abs_p1p0, mask);
    // mask |= (abs(p1 - p0) > limit) * -1;
    // mask |= (abs(q1 - q0) > limit) * -1;

    work = _mm_max_epu8(
        _mm_or_si128(_mm_subs_epu8(q2p2, q1p1), _mm_subs_epu8(q1p1, q2p2)),
        _mm_or_si128(_mm_subs_epu8(q3p3, q2p2), _mm_subs_epu8(q2p2, q3p3)));
    mask = _mm_max_epu8(work, mask);
    mask = _mm_max_epu8(mask, _mm_srli_si128(mask, 8));
    mask = _mm_subs_epu8(mask, limit_v);
    mask = _mm_cmpeq_epi8(mask, zero);
  }

  // lp filter
  {
    const __m128i t4 = _mm_set1_epi8(4);
    const __m128i t3 = _mm_set1_epi8(3);
    const __m128i t80 = _mm_set1_epi8((int8_t)0x80);
    const __m128i t1 = _mm_set1_epi16(0x1);
    __m128i qs1ps1 = _mm_xor_si128(q1p1, t80);
    __m128i qs0ps0 = _mm_xor_si128(q0p0, t80);
    __m128i qs0 = _mm_xor_si128(p0q0, t80);
    __m128i qs1 = _mm_xor_si128(p1q1, t80);
    __m128i filt;
    __m128i work_a;
    __m128i filter1, filter2;
    __m128i flat2_q6p6, flat2_q5p5, flat2_q4p4, flat2_q3p3, flat2_q2p2;
    __m128i flat2_q1p1, flat2_q0p0, flat_q2p2, flat_q1p1, flat_q0p0;

    filt = _mm_and_si128(_mm_subs_epi8(qs1ps1, qs1), hev);
    work_a = _mm_subs_epi8(qs0, qs0ps0);
    filt = _mm_adds_epi8(filt, work_a);
    filt = _mm_adds_epi8(filt, work_a);
    filt = _mm_adds_epi8(filt, work_a);
    /* (vpx_filter + 3 * (qs0 - ps0)) & mask */
    filt = _mm_and_si128(filt, mask);

    filter1 = _mm_adds_epi8(filt, t4);
    filter2 = _mm_adds_epi8(filt, t3);

    filter1 = _mm_unpacklo_epi8(zero, filter1);
    filter1 = _mm_srai_epi16(filter1, 0xB);
    filter2 = _mm_unpacklo_epi8(zero, filter2);
    filter2 = _mm_srai_epi16(filter2, 0xB);

    /* Filter1 >> 3 */
    filt = _mm_packs_epi16(filter2, _mm_subs_epi16(zero, filter1));
    qs0ps0 = _mm_xor_si128(_mm_adds_epi8(qs0ps0, filt), t80);

    /* filt >> 1 */
    filt = _mm_adds_epi16(filter1, t1);
    filt = _mm_srai_epi16(filt, 1);
    filt = _mm_andnot_si128(_mm_srai_epi16(_mm_unpacklo_epi8(zero, hev), 0x8),
                            filt);
    filt = _mm_packs_epi16(filt, _mm_subs_epi16(zero, filt));
    qs1ps1 = _mm_xor_si128(_mm_adds_epi8(qs1ps1, filt), t80);
    // loopfilter done

    {
      __m128i work;
      flat = _mm_max_epu8(
          _mm_or_si128(_mm_subs_epu8(q2p2, q0p0), _mm_subs_epu8(q0p0, q2p2)),
          _mm_or_si128(_mm_subs_epu8(q3p3, q0p0), _mm_subs_epu8(q0p0, q3p3)));
      flat = _mm_max_epu8(abs_p1p0, flat);
      flat = _mm_max_epu8(flat, _mm_srli_si128(flat, 8));
      flat = _mm_subs_epu8(flat, one);
      flat = _mm_cmpeq_epi8(flat, zero);
      flat = _mm_and_si128(flat, mask);

      q5p5 = _mm_loadl_epi64((__m128i *)(s - 6 * pitch));
      q5p5 = _mm_castps_si128(
          _mm_loadh_pi(_mm_castsi128_ps(q5p5), (__m64 *)(s + 5 * pitch)));

      q6p6 = _mm_loadl_epi64((__m128i *)(s - 7 * pitch));
      q6p6 = _mm_castps_si128(
          _mm_loadh_pi(_mm_castsi128_ps(q6p6), (__m64 *)(s + 6 * pitch)));

      flat2 = _mm_max_epu8(
          _mm_or_si128(_mm_subs_epu8(q4p4, q0p0), _mm_subs_epu8(q0p0, q4p4)),
          _mm_or_si128(_mm_subs_epu8(q5p5, q0p0), _mm_subs_epu8(q0p0, q5p5)));

      q7p7 = _mm_loadl_epi64((__m128i *)(s - 8 * pitch));
      q7p7 = _mm_castps_si128(
          _mm_loadh_pi(_mm_castsi128_ps(q7p7), (__m64 *)(s + 7 * pitch)));

      work = _mm_max_epu8(
          _mm_or_si128(_mm_subs_epu8(q6p6, q0p0), _mm_subs_epu8(q0p0, q6p6)),
          _mm_or_si128(_mm_subs_epu8(q7p7, q0p0), _mm_subs_epu8(q0p0, q7p7)));

      flat2 = _mm_max_epu8(work, flat2);
      flat2 = _mm_max_epu8(flat2, _mm_srli_si128(flat2, 8));
      flat2 = _mm_subs_epu8(flat2, one);
      flat2 = _mm_cmpeq_epi8(flat2, zero);
      flat2 = _mm_and_si128(flat2, flat);  // flat2 & flat & mask
    }

    // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    // flat and wide flat calculations
    {
      const __m128i eight = _mm_set1_epi16(8);
      const __m128i four = _mm_set1_epi16(4);
      __m128i p7_16, p6_16, p5_16, p4_16, p3_16, p2_16, p1_16, p0_16;
      __m128i q7_16, q6_16, q5_16, q4_16, q3_16, q2_16, q1_16, q0_16;
      __m128i pixelFilter_p, pixelFilter_q;
      __m128i pixetFilter_p2p1p0, pixetFilter_q2q1q0;
      __m128i sum_p7, sum_q7, sum_p3, sum_q3, res_p, res_q;

      p7_16 = _mm_unpacklo_epi8(q7p7, zero);
      p6_16 = _mm_unpacklo_epi8(q6p6, zero);
      p5_16 = _mm_unpacklo_epi8(q5p5, zero);
      p4_16 = _mm_unpacklo_epi8(q4p4, zero);
      p3_16 = _mm_unpacklo_epi8(q3p3, zero);
      p2_16 = _mm_unpacklo_epi8(q2p2, zero);
      p1_16 = _mm_unpacklo_epi8(q1p1, zero);
      p0_16 = _mm_unpacklo_epi8(q0p0, zero);
      q0_16 = _mm_unpackhi_epi8(q0p0, zero);
      q1_16 = _mm_unpackhi_epi8(q1p1, zero);
      q2_16 = _mm_unpackhi_epi8(q2p2, zero);
      q3_16 = _mm_unpackhi_epi8(q3p3, zero);
      q4_16 = _mm_unpackhi_epi8(q4p4, zero);
      q5_16 = _mm_unpackhi_epi8(q5p5, zero);
      q6_16 = _mm_unpackhi_epi8(q6p6, zero);
      q7_16 = _mm_unpackhi_epi8(q7p7, zero);

      pixelFilter_p = _mm_add_epi16(_mm_add_epi16(p6_16, p5_16),
                                    _mm_add_epi16(p4_16, p3_16));
      pixelFilter_q = _mm_add_epi16(_mm_add_epi16(q6_16, q5_16),
                                    _mm_add_epi16(q4_16, q3_16));

      pixetFilter_p2p1p0 = _mm_add_epi16(p0_16, _mm_add_epi16(p2_16, p1_16));
      pixelFilter_p = _mm_add_epi16(pixelFilter_p, pixetFilter_p2p1p0);

      pixetFilter_q2q1q0 = _mm_add_epi16(q0_16, _mm_add_epi16(q2_16, q1_16));
      pixelFilter_q = _mm_add_epi16(pixelFilter_q, pixetFilter_q2q1q0);
      pixelFilter_p =
          _mm_add_epi16(eight, _mm_add_epi16(pixelFilter_p, pixelFilter_q));
      pixetFilter_p2p1p0 = _mm_add_epi16(
          four, _mm_add_epi16(pixetFilter_p2p1p0, pixetFilter_q2q1q0));
      res_p = _mm_srli_epi16(
          _mm_add_epi16(pixelFilter_p, _mm_add_epi16(p7_16, p0_16)), 4);
      res_q = _mm_srli_epi16(
          _mm_add_epi16(pixelFilter_p, _mm_add_epi16(q7_16, q0_16)), 4);
      flat2_q0p0 = _mm_packus_epi16(res_p, res_q);
      res_p = _mm_srli_epi16(
          _mm_add_epi16(pixetFilter_p2p1p0, _mm_add_epi16(p3_16, p0_16)), 3);
      res_q = _mm_srli_epi16(
          _mm_add_epi16(pixetFilter_p2p1p0, _mm_add_epi16(q3_16, q0_16)), 3);

      flat_q0p0 = _mm_packus_epi16(res_p, res_q);

      sum_p7 = _mm_add_epi16(p7_16, p7_16);
      sum_q7 = _mm_add_epi16(q7_16, q7_16);
      sum_p3 = _mm_add_epi16(p3_16, p3_16);
      sum_q3 = _mm_add_epi16(q3_16, q3_16);

      pixelFilter_q = _mm_sub_epi16(pixelFilter_p, p6_16);
      pixelFilter_p = _mm_sub_epi16(pixelFilter_p, q6_16);
      res_p = _mm_srli_epi16(
          _mm_add_epi16(pixelFilter_p, _mm_add_epi16(sum_p7, p1_16)), 4);
      res_q = _mm_srli_epi16(
          _mm_add_epi16(pixelFilter_q, _mm_add_epi16(sum_q7, q1_16)), 4);
      flat2_q1p1 = _mm_packus_epi16(res_p, res_q);

      pixetFilter_q2q1q0 = _mm_sub_epi16(pixetFilter_p2p1p0, p2_16);
      pixetFilter_p2p1p0 = _mm_sub_epi16(pixetFilter_p2p1p0, q2_16);
      res_p = _mm_srli_epi16(
          _mm_add_epi16(pixetFilter_p2p1p0, _mm_add_epi16(sum_p3, p1_16)), 3);
      res_q = _mm_srli_epi16(
          _mm_add_epi16(pixetFilter_q2q1q0, _mm_add_epi16(sum_q3, q1_16)), 3);
      flat_q1p1 = _mm_packus_epi16(res_p, res_q);

      sum_p7 = _mm_add_epi16(sum_p7, p7_16);
      sum_q7 = _mm_add_epi16(sum_q7, q7_16);
      sum_p3 = _mm_add_epi16(sum_p3, p3_16);
      sum_q3 = _mm_add_epi16(sum_q3, q3_16);

      pixelFilter_p = _mm_sub_epi16(pixelFilter_p, q5_16);
      pixelFilter_q = _mm_sub_epi16(pixelFilter_q, p5_16);
      res_p = _mm_srli_epi16(
          _mm_add_epi16(pixelFilter_p, _mm_add_epi16(sum_p7, p2_16)), 4);
      res_q = _mm_srli_epi16(
          _mm_add_epi16(pixelFilter_q, _mm_add_epi16(sum_q7, q2_16)), 4);
      flat2_q2p2 = _mm_packus_epi16(res_p, res_q);

      pixetFilter_p2p1p0 = _mm_sub_epi16(pixetFilter_p2p1p0, q1_16);
      pixetFilter_q2q1q0 = _mm_sub_epi16(pixetFilter_q2q1q0, p1_16);

      res_p = _mm_srli_epi16(
          _mm_add_epi16(pixetFilter_p2p1p0, _mm_add_epi16(sum_p3, p2_16)), 3);
      res_q = _mm_srli_epi16(
          _mm_add_epi16(pixetFilter_q2q1q0, _mm_add_epi16(sum_q3, q2_16)), 3);
      flat_q2p2 = _mm_packus_epi16(res_p, res_q);

      sum_p7 = _mm_add_epi16(sum_p7, p7_16);
      sum_q7 = _mm_add_epi16(sum_q7, q7_16);
      pixelFilter_p = _mm_sub_epi16(pixelFilter_p, q4_16);
      pixelFilter_q = _mm_sub_epi16(pixelFilter_q, p4_16);
      res_p = _mm_srli_epi16(
          _mm_add_epi16(pixelFilter_p, _mm_add_epi16(sum_p7, p3_16)), 4);
      res_q = _mm_srli_epi16(
          _mm_add_epi16(pixelFilter_q, _mm_add_epi16(sum_q7, q3_16)), 4);
      flat2_q3p3 = _mm_packus_epi16(res_p, res_q);

      sum_p7 = _mm_add_epi16(sum_p7, p7_16);
      sum_q7 = _mm_add_epi16(sum_q7, q7_16);
      pixelFilter_p = _mm_sub_epi16(pixelFilter_p, q3_16);
      pixelFilter_q = _mm_sub_epi16(pixelFilter_q, p3_16);
      res_p = _mm_srli_epi16(
          _mm_add_epi16(pixelFilter_p, _mm_add_epi16(sum_p7, p4_16)), 4);
      res_q = _mm_srli_epi16(
          _mm_add_epi16(pixelFilter_q, _mm_add_epi16(sum_q7, q4_16)), 4);
      flat2_q4p4 = _mm_packus_epi16(res_p, res_q);

      sum_p7 = _mm_add_epi16(sum_p7, p7_16);
      sum_q7 = _mm_add_epi16(sum_q7, q7_16);
      pixelFilter_p = _mm_sub_epi16(pixelFilter_p, q2_16);
      pixelFilter_q = _mm_sub_epi16(pixelFilter_q, p2_16);
      res_p = _mm_srli_epi16(
          _mm_add_epi16(pixelFilter_p, _mm_add_epi16(sum_p7, p5_16)), 4);
      res_q = _mm_srli_epi16(
          _mm_add_epi16(pixelFilter_q, _mm_add_epi16(sum_q7, q5_16)), 4);
      flat2_q5p5 = _mm_packus_epi16(res_p, res_q);

      sum_p7 = _mm_add_epi16(sum_p7, p7_16);
      sum_q7 = _mm_add_epi16(sum_q7, q7_16);
      pixelFilter_p = _mm_sub_epi16(pixelFilter_p, q1_16);
      pixelFilter_q = _mm_sub_epi16(pixelFilter_q, p1_16);
      res_p = _mm_srli_epi16(
          _mm_add_epi16(pixelFilter_p, _mm_add_epi16(sum_p7, p6_16)), 4);
      res_q = _mm_srli_epi16(
          _mm_add_epi16(pixelFilter_q, _mm_add_epi16(sum_q7, q6_16)), 4);
      flat2_q6p6 = _mm_packus_epi16(res_p, res_q);
    }
    // wide flat
    // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    flat = _mm_shuffle_epi32(flat, 68);
    flat2 = _mm_shuffle_epi32(flat2, 68);

    q2p2 = _mm_andnot_si128(flat, q2p2);
    flat_q2p2 = _mm_and_si128(flat, flat_q2p2);
    q2p2 = _mm_or_si128(q2p2, flat_q2p2);

    qs1ps1 = _mm_andnot_si128(flat, qs1ps1);
    flat_q1p1 = _mm_and_si128(flat, flat_q1p1);
    q1p1 = _mm_or_si128(qs1ps1, flat_q1p1);

    qs0ps0 = _mm_andnot_si128(flat, qs0ps0);
    flat_q0p0 = _mm_and_si128(flat, flat_q0p0);
    q0p0 = _mm_or_si128(qs0ps0, flat_q0p0);

    q6p6 = _mm_andnot_si128(flat2, q6p6);
    flat2_q6p6 = _mm_and_si128(flat2, flat2_q6p6);
    q6p6 = _mm_or_si128(q6p6, flat2_q6p6);
    _mm_storel_epi64((__m128i *)(s - 7 * pitch), q6p6);
    _mm_storeh_pi((__m64 *)(s + 6 * pitch), _mm_castsi128_ps(q6p6));

    q5p5 = _mm_andnot_si128(flat2, q5p5);
    flat2_q5p5 = _mm_and_si128(flat2, flat2_q5p5);
    q5p5 = _mm_or_si128(q5p5, flat2_q5p5);
    _mm_storel_epi64((__m128i *)(s - 6 * pitch), q5p5);
    _mm_storeh_pi((__m64 *)(s + 5 * pitch), _mm_castsi128_ps(q5p5));

    q4p4 = _mm_andnot_si128(flat2, q4p4);
    flat2_q4p4 = _mm_and_si128(flat2, flat2_q4p4);
    q4p4 = _mm_or_si128(q4p4, flat2_q4p4);
    _mm_storel_epi64((__m128i *)(s - 5 * pitch), q4p4);
    _mm_storeh_pi((__m64 *)(s + 4 * pitch), _mm_castsi128_ps(q4p4));

    q3p3 = _mm_andnot_si128(flat2, q3p3);
    flat2_q3p3 = _mm_and_si128(flat2, flat2_q3p3);
    q3p3 = _mm_or_si128(q3p3, flat2_q3p3);
    _mm_storel_epi64((__m128i *)(s - 4 * pitch), q3p3);
    _mm_storeh_pi((__m64 *)(s + 3 * pitch), _mm_castsi128_ps(q3p3));

    q2p2 = _mm_andnot_si128(flat2, q2p2);
    flat2_q2p2 = _mm_and_si128(flat2, flat2_q2p2);
    q2p2 = _mm_or_si128(q2p2, flat2_q2p2);
    _mm_storel_epi64((__m128i *)(s - 3 * pitch), q2p2);
    _mm_storeh_pi((__m64 *)(s + 2 * pitch), _mm_castsi128_ps(q2p2));

    q1p1 = _mm_andnot_si128(flat2, q1p1);
    flat2_q1p1 = _mm_and_si128(flat2, flat2_q1p1);
    q1p1 = _mm_or_si128(q1p1, flat2_q1p1);
    _mm_storel_epi64((__m128i *)(s - 2 * pitch), q1p1);
    _mm_storeh_pi((__m64 *)(s + 1 * pitch), _mm_castsi128_ps(q1p1));

    q0p0 = _mm_andnot_si128(flat2, q0p0);
    flat2_q0p0 = _mm_and_si128(flat2, flat2_q0p0);
    q0p0 = _mm_or_si128(q0p0, flat2_q0p0);
    _mm_storel_epi64((__m128i *)(s - 1 * pitch), q0p0);
    _mm_storeh_pi((__m64 *)(s - 0 * pitch), _mm_castsi128_ps(q0p0));
  }
}

static INLINE __m128i abs_diff_u8_sse2(const __m128i a, const __m128i b) {
  return _mm_or_si128(_mm_subs_epu8(a, b), _mm_subs_epu8(b, a));
}

static INLINE __m256i pack_m128i_avx2(const __m128i lo, const __m128i hi) {
  return _mm256_inserti128_si256(_mm256_castsi128_si256(lo), hi, 1);
}

// Computes filter mask and hev mask for 16 8-bit edges (p[0..3], q[0..3]).
static INLINE void lpf_hev_mask_16_xmm(
    const __m128i *p /*p[4]*/, const __m128i *q /*q[4]*/,
    const __m128i *thresh_v, const __m128i *limit_v, const __m128i *blimit_v,
    __m128i *const mask_out, __m128i *const hev_out,
    __m128i *const max_p1p0_out) {
  const __m128i zero = _mm_setzero_si128();
  const __m128i fe = _mm_set1_epi8((int8_t)0xfe);
  const __m128i ff = _mm_cmpeq_epi8(zero, zero);
  const __m128i abs_p1p0 = abs_diff_u8_sse2(p[1], p[0]);
  const __m128i abs_q1q0 = abs_diff_u8_sse2(q[1], q[0]);
  const __m128i max_p1p0 = _mm_max_epu8(abs_p1p0, abs_q1q0);
  __m128i abs_p0q0 = abs_diff_u8_sse2(p[0], q[0]);
  __m128i abs_p1q1 = abs_diff_u8_sse2(p[1], q[1]);
  __m128i hev, mask, work;

  *max_p1p0_out = max_p1p0;
  hev = _mm_subs_epu8(max_p1p0, *thresh_v);
  *hev_out = _mm_xor_si128(_mm_cmpeq_epi8(hev, zero), ff);

  abs_p0q0 = _mm_adds_epu8(abs_p0q0, abs_p0q0);
  abs_p1q1 = _mm_srli_epi16(_mm_and_si128(abs_p1q1, fe), 1);
  mask = _mm_subs_epu8(_mm_adds_epu8(abs_p0q0, abs_p1q1), *blimit_v);
  mask = _mm_xor_si128(_mm_cmpeq_epi8(mask, zero), ff);
  mask = _mm_max_epu8(max_p1p0, mask);
  work =
      _mm_max_epu8(abs_diff_u8_sse2(p[2], p[1]), abs_diff_u8_sse2(p[3], p[2]));
  mask = _mm_max_epu8(work, mask);
  work =
      _mm_max_epu8(abs_diff_u8_sse2(q[2], q[1]), abs_diff_u8_sse2(q[3], q[2]));
  mask = _mm_max_epu8(work, mask);
  *mask_out = _mm_cmpeq_epi8(_mm_subs_epu8(mask, *limit_v), zero);
}

// Applies 8-bit filter4 to 16 edges (p[0..1], q[0..1]) in 128-bit XMMs.
static INLINE void lpf_filter4_16_xmm(
    const __m128i *p /*p[2]*/, const __m128i *q /*q[2]*/, const __m128i *mask,
    const __m128i *hev, __m128i *const ps0_out, __m128i *const ps1_out,
    __m128i *const qs0_out, __m128i *const qs1_out) {
  const __m128i zero = _mm_setzero_si128();
  const __m128i t4 = _mm_set1_epi8(4);
  const __m128i t3 = _mm_set1_epi8(3);
  const __m128i t80 = _mm_set1_epi8((int8_t)0x80);
  const __m128i te0 = _mm_set1_epi8((int8_t)0xe0);
  const __m128i t1f = _mm_set1_epi8(0x1f);
  const __m128i t1 = _mm_set1_epi8(1);
  const __m128i t7f = _mm_set1_epi8(0x7f);
  __m128i ps1 = _mm_xor_si128(p[1], t80);
  __m128i ps0 = _mm_xor_si128(p[0], t80);
  __m128i qs0 = _mm_xor_si128(q[0], t80);
  __m128i qs1 = _mm_xor_si128(q[1], t80);
  __m128i work_a = _mm_subs_epi8(qs0, ps0);
  __m128i filt = _mm_and_si128(_mm_subs_epi8(ps1, qs1), *hev);
  __m128i filter1, filter2;

  filt = _mm_adds_epi8(filt, work_a);
  filt = _mm_adds_epi8(filt, work_a);
  filt = _mm_adds_epi8(filt, work_a);
  filt = _mm_and_si128(filt, *mask);

  filter1 = _mm_adds_epi8(filt, t4);
  filter2 = _mm_adds_epi8(filt, t3);

  work_a = _mm_cmpgt_epi8(zero, filter1);
  filter1 = _mm_srli_epi16(filter1, 3);
  work_a = _mm_and_si128(work_a, te0);
  filter1 = _mm_and_si128(filter1, t1f);
  filter1 = _mm_or_si128(filter1, work_a);
  *qs0_out = _mm_xor_si128(_mm_subs_epi8(qs0, filter1), t80);

  work_a = _mm_cmpgt_epi8(zero, filter2);
  filter2 = _mm_srli_epi16(filter2, 3);
  work_a = _mm_and_si128(work_a, te0);
  filter2 = _mm_and_si128(filter2, t1f);
  filter2 = _mm_or_si128(filter2, work_a);
  *ps0_out = _mm_xor_si128(_mm_adds_epi8(ps0, filter2), t80);

  filt = _mm_adds_epi8(filter1, t1);
  work_a = _mm_cmpgt_epi8(zero, filt);
  filt = _mm_srli_epi16(filt, 1);
  work_a = _mm_and_si128(work_a, t80);
  filt = _mm_and_si128(filt, t7f);
  filt = _mm_or_si128(filt, work_a);
  filt = _mm_andnot_si128(*hev, filt);
  *ps1_out = _mm_xor_si128(_mm_adds_epi8(ps1, filt), t80);
  *qs1_out = _mm_xor_si128(_mm_subs_epi8(qs1, filt), t80);
}

static INLINE void store_dual_row_pair_avx2(uint8_t *p_dst, uint8_t *q_dst,
                                            __m256i pq) {
  _mm_storeu_si128((__m128i *)p_dst, _mm256_castsi256_si128(pq));
  _mm_storeu_si128((__m128i *)q_dst, _mm256_extracti128_si256(pq, 1));
}

void vpx_lpf_horizontal_16_dual_avx2(unsigned char *s, int pitch,
                                     const unsigned char *blimit,
                                     const unsigned char *limit,
                                     const unsigned char *thresh) {
  const __m128i zero = _mm_setzero_si128();
  const __m128i one = _mm_set1_epi8(1);
  const __m128i thresh_v =
      _mm_broadcastb_epi8(_mm_cvtsi32_si128((int)thresh[0]));
  const __m128i limit_v = _mm_broadcastb_epi8(_mm_cvtsi32_si128((int)limit[0]));
  const __m128i blimit_v =
      _mm_broadcastb_epi8(_mm_cvtsi32_si128((int)blimit[0]));
  const __m128i p[4] = {
    _mm_loadu_si128((const __m128i *)(s - 1 * pitch)),
    _mm_loadu_si128((const __m128i *)(s - 2 * pitch)),
    _mm_loadu_si128((const __m128i *)(s - 3 * pitch)),
    _mm_loadu_si128((const __m128i *)(s - 4 * pitch)),
  };
  const __m128i q[4] = {
    _mm_loadu_si128((const __m128i *)(s + 0 * pitch)),
    _mm_loadu_si128((const __m128i *)(s + 1 * pitch)),
    _mm_loadu_si128((const __m128i *)(s + 2 * pitch)),
    _mm_loadu_si128((const __m128i *)(s + 3 * pitch)),
  };
  const __m128i p4 = _mm_loadu_si128((const __m128i *)(s - 5 * pitch));
  const __m128i q4 = _mm_loadu_si128((const __m128i *)(s + 4 * pitch));
  __m128i mask, hev, max_p1p0, ps0, ps1, qs0, qs1;
  __m128i work, flat, flat2, p5, q5, p6, q6, p7, q7;

  lpf_hev_mask_16_xmm(p, q, &thresh_v, &limit_v, &blimit_v, &mask, &hev,
                      &max_p1p0);
  lpf_filter4_16_xmm(p, q, &mask, &hev, &ps0, &ps1, &qs0, &qs1);

  work =
      _mm_max_epu8(abs_diff_u8_sse2(p[2], p[0]), abs_diff_u8_sse2(q[2], q[0]));
  flat = _mm_max_epu8(work, max_p1p0);
  work =
      _mm_max_epu8(abs_diff_u8_sse2(p[3], p[0]), abs_diff_u8_sse2(q[3], q[0]));
  flat = _mm_subs_epu8(_mm_max_epu8(work, flat), one);
  flat = _mm_and_si128(_mm_cmpeq_epi8(flat, zero), mask);

  p5 = _mm_loadu_si128((const __m128i *)(s - 6 * pitch));
  q5 = _mm_loadu_si128((const __m128i *)(s + 5 * pitch));
  flat2 = _mm_max_epu8(abs_diff_u8_sse2(p4, p[0]), abs_diff_u8_sse2(q4, q[0]));
  work = _mm_max_epu8(abs_diff_u8_sse2(p5, p[0]), abs_diff_u8_sse2(q5, q[0]));
  flat2 = _mm_max_epu8(work, flat2);
  p6 = _mm_loadu_si128((const __m128i *)(s - 7 * pitch));
  q6 = _mm_loadu_si128((const __m128i *)(s + 6 * pitch));
  work = _mm_max_epu8(abs_diff_u8_sse2(p6, p[0]), abs_diff_u8_sse2(q6, q[0]));
  flat2 = _mm_max_epu8(work, flat2);
  p7 = _mm_loadu_si128((const __m128i *)(s - 8 * pitch));
  q7 = _mm_loadu_si128((const __m128i *)(s + 7 * pitch));
  work = _mm_max_epu8(abs_diff_u8_sse2(p7, p[0]), abs_diff_u8_sse2(q7, q[0]));
  flat2 = _mm_subs_epu8(_mm_max_epu8(work, flat2), one);
  flat2 = _mm_and_si128(_mm_cmpeq_epi8(flat2, zero), flat);

  {
    const __m256i eight = _mm256_set1_epi16(8);
    const __m256i four = _mm256_set1_epi16(4);
    const __m256i flat256 = pack_m128i_avx2(flat, flat);
    const __m256i flat2_256 = pack_m128i_avx2(flat2, flat2);
    const __m256i p256_7 = _mm256_cvtepu8_epi16(p7);
    const __m256i p256_6 = _mm256_cvtepu8_epi16(p6);
    const __m256i p256_5 = _mm256_cvtepu8_epi16(p5);
    const __m256i p256_4 = _mm256_cvtepu8_epi16(p4);
    const __m256i p256_3 = _mm256_cvtepu8_epi16(p[3]);
    const __m256i p256_2 = _mm256_cvtepu8_epi16(p[2]);
    const __m256i p256_1 = _mm256_cvtepu8_epi16(p[1]);
    const __m256i p256_0 = _mm256_cvtepu8_epi16(p[0]);
    const __m256i q256_0 = _mm256_cvtepu8_epi16(q[0]);
    const __m256i q256_1 = _mm256_cvtepu8_epi16(q[1]);
    const __m256i q256_2 = _mm256_cvtepu8_epi16(q[2]);
    const __m256i q256_3 = _mm256_cvtepu8_epi16(q[3]);
    const __m256i q256_4 = _mm256_cvtepu8_epi16(q4);
    const __m256i q256_5 = _mm256_cvtepu8_epi16(q5);
    const __m256i q256_6 = _mm256_cvtepu8_epi16(q6);
    const __m256i q256_7 = _mm256_cvtepu8_epi16(q7);
    __m256i pixel_p, pixel_q, flat_p210, flat_q210;
    __m256i sum_p7, sum_q7, sum_p3, sum_q3, res_p, res_q, flat_pq, flat2_pq, pq;

    pixel_p = _mm256_add_epi16(_mm256_add_epi16(p256_6, p256_5),
                               _mm256_add_epi16(p256_4, p256_3));
    pixel_q = _mm256_add_epi16(_mm256_add_epi16(q256_6, q256_5),
                               _mm256_add_epi16(q256_4, q256_3));
    flat_p210 = _mm256_add_epi16(p256_0, _mm256_add_epi16(p256_2, p256_1));
    flat_q210 = _mm256_add_epi16(q256_0, _mm256_add_epi16(q256_2, q256_1));
    pixel_p = _mm256_add_epi16(
        eight, _mm256_add_epi16(_mm256_add_epi16(pixel_p, flat_p210),
                                _mm256_add_epi16(pixel_q, flat_q210)));
    flat_p210 = _mm256_add_epi16(four, _mm256_add_epi16(flat_p210, flat_q210));

    // Step 0: filter p0, q0 incrementally and store immediately.
    res_p = _mm256_srli_epi16(
        _mm256_add_epi16(pixel_p, _mm256_add_epi16(p256_7, p256_0)), 4);
    res_q = _mm256_srli_epi16(
        _mm256_add_epi16(pixel_p, _mm256_add_epi16(q256_7, q256_0)), 4);
    flat2_pq =
        _mm256_permute4x64_epi64(_mm256_packus_epi16(res_p, res_q), 0xD8);
    res_p = _mm256_srli_epi16(
        _mm256_add_epi16(flat_p210, _mm256_add_epi16(p256_3, p256_0)), 3);
    res_q = _mm256_srli_epi16(
        _mm256_add_epi16(flat_p210, _mm256_add_epi16(q256_3, q256_0)), 3);
    flat_pq = _mm256_permute4x64_epi64(_mm256_packus_epi16(res_p, res_q), 0xD8);
    pq = _mm256_blendv_epi8(pack_m128i_avx2(ps0, qs0), flat_pq, flat256);
    pq = _mm256_blendv_epi8(pq, flat2_pq, flat2_256);
    store_dual_row_pair_avx2(s - 1 * pitch, s - 0 * pitch, pq);

    // Step 1: filter p1, q1.
    sum_p7 = _mm256_add_epi16(p256_7, p256_7);
    sum_q7 = _mm256_add_epi16(q256_7, q256_7);
    sum_p3 = _mm256_add_epi16(p256_3, p256_3);
    sum_q3 = _mm256_add_epi16(q256_3, q256_3);
    pixel_q = _mm256_sub_epi16(pixel_p, p256_6);
    pixel_p = _mm256_sub_epi16(pixel_p, q256_6);
    res_p = _mm256_srli_epi16(
        _mm256_add_epi16(pixel_p, _mm256_add_epi16(sum_p7, p256_1)), 4);
    res_q = _mm256_srli_epi16(
        _mm256_add_epi16(pixel_q, _mm256_add_epi16(sum_q7, q256_1)), 4);
    flat2_pq =
        _mm256_permute4x64_epi64(_mm256_packus_epi16(res_p, res_q), 0xD8);
    flat_q210 = _mm256_sub_epi16(flat_p210, p256_2);
    flat_p210 = _mm256_sub_epi16(flat_p210, q256_2);
    res_p = _mm256_srli_epi16(
        _mm256_add_epi16(flat_p210, _mm256_add_epi16(sum_p3, p256_1)), 3);
    res_q = _mm256_srli_epi16(
        _mm256_add_epi16(flat_q210, _mm256_add_epi16(sum_q3, q256_1)), 3);
    flat_pq = _mm256_permute4x64_epi64(_mm256_packus_epi16(res_p, res_q), 0xD8);
    pq = _mm256_blendv_epi8(pack_m128i_avx2(ps1, qs1), flat_pq, flat256);
    pq = _mm256_blendv_epi8(pq, flat2_pq, flat2_256);
    store_dual_row_pair_avx2(s - 2 * pitch, s + 1 * pitch, pq);

    // Step 2: filter p2, q2.
    sum_p7 = _mm256_add_epi16(sum_p7, p256_7);
    sum_q7 = _mm256_add_epi16(sum_q7, q256_7);
    sum_p3 = _mm256_add_epi16(sum_p3, p256_3);
    sum_q3 = _mm256_add_epi16(sum_q3, q256_3);
    pixel_p = _mm256_sub_epi16(pixel_p, q256_5);
    pixel_q = _mm256_sub_epi16(pixel_q, p256_5);
    res_p = _mm256_srli_epi16(
        _mm256_add_epi16(pixel_p, _mm256_add_epi16(sum_p7, p256_2)), 4);
    res_q = _mm256_srli_epi16(
        _mm256_add_epi16(pixel_q, _mm256_add_epi16(sum_q7, q256_2)), 4);
    flat2_pq =
        _mm256_permute4x64_epi64(_mm256_packus_epi16(res_p, res_q), 0xD8);
    flat_p210 = _mm256_sub_epi16(flat_p210, q256_1);
    flat_q210 = _mm256_sub_epi16(flat_q210, p256_1);
    res_p = _mm256_srli_epi16(
        _mm256_add_epi16(flat_p210, _mm256_add_epi16(sum_p3, p256_2)), 3);
    res_q = _mm256_srli_epi16(
        _mm256_add_epi16(flat_q210, _mm256_add_epi16(sum_q3, q256_2)), 3);
    flat_pq = _mm256_permute4x64_epi64(_mm256_packus_epi16(res_p, res_q), 0xD8);
    pq = _mm256_blendv_epi8(pack_m128i_avx2(p[2], q[2]), flat_pq, flat256);
    pq = _mm256_blendv_epi8(pq, flat2_pq, flat2_256);
    store_dual_row_pair_avx2(s - 3 * pitch, s + 2 * pitch, pq);

    // Step 3: filter p3, q3.
    sum_p7 = _mm256_add_epi16(sum_p7, p256_7);
    sum_q7 = _mm256_add_epi16(sum_q7, q256_7);
    pixel_p = _mm256_sub_epi16(pixel_p, q256_4);
    pixel_q = _mm256_sub_epi16(pixel_q, p256_4);
    res_p = _mm256_srli_epi16(
        _mm256_add_epi16(pixel_p, _mm256_add_epi16(sum_p7, p256_3)), 4);
    res_q = _mm256_srli_epi16(
        _mm256_add_epi16(pixel_q, _mm256_add_epi16(sum_q7, q256_3)), 4);
    flat2_pq =
        _mm256_permute4x64_epi64(_mm256_packus_epi16(res_p, res_q), 0xD8);
    pq = _mm256_blendv_epi8(pack_m128i_avx2(p[3], q[3]), flat2_pq, flat2_256);
    store_dual_row_pair_avx2(s - 4 * pitch, s + 3 * pitch, pq);

    // Step 4: filter p4, q4.
    sum_p7 = _mm256_add_epi16(sum_p7, p256_7);
    sum_q7 = _mm256_add_epi16(sum_q7, q256_7);
    pixel_p = _mm256_sub_epi16(pixel_p, q256_3);
    pixel_q = _mm256_sub_epi16(pixel_q, p256_3);
    res_p = _mm256_srli_epi16(
        _mm256_add_epi16(pixel_p, _mm256_add_epi16(sum_p7, p256_4)), 4);
    res_q = _mm256_srli_epi16(
        _mm256_add_epi16(pixel_q, _mm256_add_epi16(sum_q7, q256_4)), 4);
    flat2_pq =
        _mm256_permute4x64_epi64(_mm256_packus_epi16(res_p, res_q), 0xD8);
    pq = _mm256_blendv_epi8(pack_m128i_avx2(p4, q4), flat2_pq, flat2_256);
    store_dual_row_pair_avx2(s - 5 * pitch, s + 4 * pitch, pq);

    // Step 5: filter p5, q5.
    sum_p7 = _mm256_add_epi16(sum_p7, p256_7);
    sum_q7 = _mm256_add_epi16(sum_q7, q256_7);
    pixel_p = _mm256_sub_epi16(pixel_p, q256_2);
    pixel_q = _mm256_sub_epi16(pixel_q, p256_2);
    res_p = _mm256_srli_epi16(
        _mm256_add_epi16(pixel_p, _mm256_add_epi16(sum_p7, p256_5)), 4);
    res_q = _mm256_srli_epi16(
        _mm256_add_epi16(pixel_q, _mm256_add_epi16(sum_q7, q256_5)), 4);
    flat2_pq =
        _mm256_permute4x64_epi64(_mm256_packus_epi16(res_p, res_q), 0xD8);
    pq = _mm256_blendv_epi8(pack_m128i_avx2(p5, q5), flat2_pq, flat2_256);
    store_dual_row_pair_avx2(s - 6 * pitch, s + 5 * pitch, pq);

    // Step 6: filter p6, q6.
    sum_p7 = _mm256_add_epi16(sum_p7, p256_7);
    sum_q7 = _mm256_add_epi16(sum_q7, q256_7);
    pixel_p = _mm256_sub_epi16(pixel_p, q256_1);
    pixel_q = _mm256_sub_epi16(pixel_q, p256_1);
    res_p = _mm256_srli_epi16(
        _mm256_add_epi16(pixel_p, _mm256_add_epi16(sum_p7, p256_6)), 4);
    res_q = _mm256_srli_epi16(
        _mm256_add_epi16(pixel_q, _mm256_add_epi16(sum_q7, q256_6)), 4);
    flat2_pq =
        _mm256_permute4x64_epi64(_mm256_packus_epi16(res_p, res_q), 0xD8);
    pq = _mm256_blendv_epi8(pack_m128i_avx2(p6, q6), flat2_pq, flat2_256);
    store_dual_row_pair_avx2(s - 7 * pitch, s + 6 * pitch, pq);
  }
}

void vpx_lpf_horizontal_8_dual_avx2(
    uint8_t *s, int pitch, const uint8_t *blimit0, const uint8_t *limit0,
    const uint8_t *thresh0, const uint8_t *blimit1, const uint8_t *limit1,
    const uint8_t *thresh1) {
  assert(s != NULL);
  assert(blimit0 != NULL);
  assert(limit0 != NULL);
  assert(thresh0 != NULL);
  assert(blimit1 != NULL);
  assert(limit1 != NULL);
  assert(thresh1 != NULL);

  {
    const __m128i zero = _mm_setzero_si128();
    const __m128i one = _mm_set1_epi8(1);
    const __m128i thresh_v = _mm_unpacklo_epi64(_mm_set1_epi8((char)*thresh0),
                                                _mm_set1_epi8((char)*thresh1));
    const __m128i limit_v = _mm_unpacklo_epi64(_mm_set1_epi8((char)*limit0),
                                               _mm_set1_epi8((char)*limit1));
    const __m128i blimit_v = _mm_unpacklo_epi64(_mm_set1_epi8((char)*blimit0),
                                                _mm_set1_epi8((char)*blimit1));
    const __m128i p[4] = {
      _mm_loadu_si128((const __m128i *)(s - 1 * pitch)),
      _mm_loadu_si128((const __m128i *)(s - 2 * pitch)),
      _mm_loadu_si128((const __m128i *)(s - 3 * pitch)),
      _mm_loadu_si128((const __m128i *)(s - 4 * pitch)),
    };
    const __m128i q[4] = {
      _mm_loadu_si128((const __m128i *)(s + 0 * pitch)),
      _mm_loadu_si128((const __m128i *)(s + 1 * pitch)),
      _mm_loadu_si128((const __m128i *)(s + 2 * pitch)),
      _mm_loadu_si128((const __m128i *)(s + 3 * pitch)),
    };
    __m128i mask, hev, max_p1p0, ps0, ps1, qs0, qs1, flat;

    lpf_hev_mask_16_xmm(p, q, &thresh_v, &limit_v, &blimit_v, &mask, &hev,
                        &max_p1p0);
    lpf_filter4_16_xmm(p, q, &mask, &hev, &ps0, &ps1, &qs0, &qs1);

    flat = _mm_max_epu8(abs_diff_u8_sse2(p[2], p[0]),
                        abs_diff_u8_sse2(q[2], q[0]));
    flat = _mm_max_epu8(flat, max_p1p0);
    flat = _mm_max_epu8(flat, _mm_max_epu8(abs_diff_u8_sse2(p[3], p[0]),
                                           abs_diff_u8_sse2(q[3], q[0])));
    flat = _mm_and_si128(_mm_cmpeq_epi8(_mm_subs_epu8(flat, one), zero), mask);

    {
      const __m256i four16 = _mm256_set1_epi16(4);
      const __m256i flat256 = pack_m128i_avx2(flat, flat);
      const __m256i p0 = _mm256_cvtepu8_epi16(p[0]);
      const __m256i p1 = _mm256_cvtepu8_epi16(p[1]);
      const __m256i p2 = _mm256_cvtepu8_epi16(p[2]);
      const __m256i p3 = _mm256_cvtepu8_epi16(p[3]);
      const __m256i q0 = _mm256_cvtepu8_epi16(q[0]);
      const __m256i q1 = _mm256_cvtepu8_epi16(q[1]);
      const __m256i q2 = _mm256_cvtepu8_epi16(q[2]);
      const __m256i q3 = _mm256_cvtepu8_epi16(q[3]);
      const __m256i sum_p012 = _mm256_add_epi16(p0, _mm256_add_epi16(p1, p2));
      const __m256i sum_q012 = _mm256_add_epi16(q0, _mm256_add_epi16(q1, q2));
      const __m256i p3_x2 = _mm256_add_epi16(p3, p3);
      const __m256i q3_x2 = _mm256_add_epi16(q3, q3);
      __m256i sp =
          _mm256_add_epi16(four16, _mm256_add_epi16(sum_p012, sum_q012));
      __m256i sq = sp;
      __m256i flat_p, flat_q, flat_pq, pq;

      flat_p =
          _mm256_srli_epi16(_mm256_add_epi16(sp, _mm256_add_epi16(p3, p0)), 3);
      flat_q =
          _mm256_srli_epi16(_mm256_add_epi16(sq, _mm256_add_epi16(q3, q0)), 3);
      flat_pq =
          _mm256_permute4x64_epi64(_mm256_packus_epi16(flat_p, flat_q), 0xD8);
      pq = _mm256_blendv_epi8(pack_m128i_avx2(ps0, qs0), flat_pq, flat256);
      store_dual_row_pair_avx2(s - 1 * pitch, s + 0 * pitch, pq);

      sp = _mm256_sub_epi16(sp, q2);
      sq = _mm256_sub_epi16(sq, p2);
      flat_p = _mm256_srli_epi16(
          _mm256_add_epi16(sp, _mm256_add_epi16(p3_x2, p1)), 3);
      flat_q = _mm256_srli_epi16(
          _mm256_add_epi16(sq, _mm256_add_epi16(q3_x2, q1)), 3);
      flat_pq =
          _mm256_permute4x64_epi64(_mm256_packus_epi16(flat_p, flat_q), 0xD8);
      pq = _mm256_blendv_epi8(pack_m128i_avx2(ps1, qs1), flat_pq, flat256);
      store_dual_row_pair_avx2(s - 2 * pitch, s + 1 * pitch, pq);

      sp = _mm256_sub_epi16(sp, q1);
      sq = _mm256_sub_epi16(sq, p1);
      flat_p = _mm256_srli_epi16(
          _mm256_add_epi16(sp,
                           _mm256_add_epi16(_mm256_add_epi16(p3_x2, p3), p2)),
          3);
      flat_q = _mm256_srli_epi16(
          _mm256_add_epi16(sq,
                           _mm256_add_epi16(_mm256_add_epi16(q3_x2, q3), q2)),
          3);
      flat_pq =
          _mm256_permute4x64_epi64(_mm256_packus_epi16(flat_p, flat_q), 0xD8);
      pq = _mm256_blendv_epi8(pack_m128i_avx2(p[2], q[2]), flat_pq, flat256);
      store_dual_row_pair_avx2(s - 3 * pitch, s + 2 * pitch, pq);
    }
  }
}

// Computes filter mask, hev mask, and filter4 for 8 8-bit edges packed as
// qp[k] = [p_k(8B), q_k(8B)] in 128-bit XMMs.
static INLINE void lpf_filter4_8_avx2(
    const __m128i *qp /*qp[4]*/, const __m128i *thresh_v,
    const __m128i *limit_v, const __m128i *blimit_v, __m128i *const mask_out,
    __m128i *const max_p1p0_out, __m128i *const qp0_out,
    __m128i *const qp1_out) {
  const __m128i zero = _mm_setzero_si128();
  const __m128i fe = _mm_set1_epi8((char)0xfe);
  const __m128i ff = _mm_cmpeq_epi8(zero, zero);
  const __m128i qp0 = qp[0];
  const __m128i qp1 = qp[1];
  const __m128i pq0 = _mm_shuffle_epi32(qp0, 0x4E);
  const __m128i pq1 = _mm_shuffle_epi32(qp1, 0x4E);
  const __m128i abs_qp10 = abs_diff_u8_sse2(qp1, qp0);
  const __m128i abs_qp10_max =
      _mm_max_epu8(abs_qp10, _mm_shuffle_epi32(abs_qp10, 0x4E));
  const __m128i hev = _mm_xor_si128(
      _mm_cmpeq_epi8(_mm_subs_epu8(abs_qp10_max, *thresh_v), zero), ff);
  const __m128i t80 = _mm_set1_epi8((char)0x80);
  const __m128i t4 = _mm_set1_epi8(4);
  const __m128i t3 = _mm_set1_epi8(3);
  const __m128i t1_16 = _mm_set1_epi16(1);
  const __m128i ps1ps0_lo = _mm_xor_si128(_mm_unpacklo_epi64(qp1, qp0), t80);
  const __m128i qs1qs0_lo = _mm_xor_si128(_mm_unpackhi_epi64(qp1, qp0), t80);
  const __m128i p0_s = _mm_srli_si128(ps1ps0_lo, 8);
  const __m128i q0_s = _mm_srli_si128(qs1qs0_lo, 8);
  const __m128i d = _mm_subs_epi8(q0_s, p0_s);
  __m128i abs_p0q0 = abs_diff_u8_sse2(qp0, pq0);
  __m128i abs_p1q1 = abs_diff_u8_sse2(qp1, pq1);
  __m128i mask, inner, filt, f1_8, f2_8, f1_16, f2_16, delta0_8, fo_16, fo_8;

  *max_p1p0_out = abs_qp10_max;

  abs_p0q0 = _mm_adds_epu8(abs_p0q0, abs_p0q0);
  abs_p1q1 = _mm_srli_epi16(_mm_and_si128(abs_p1q1, fe), 1);
  mask = _mm_subs_epu8(_mm_adds_epu8(abs_p0q0, abs_p1q1), *blimit_v);
  mask = _mm_xor_si128(_mm_cmpeq_epi8(mask, zero), ff);

  inner = _mm_max_epu8(abs_diff_u8_sse2(qp[2], qp1),
                       abs_diff_u8_sse2(qp[3], qp[2]));
  inner = _mm_max_epu8(inner, _mm_shuffle_epi32(inner, 0x4E));
  mask = _mm_max_epu8(mask, _mm_max_epu8(inner, abs_qp10_max));
  mask = _mm_cmpeq_epi8(_mm_subs_epu8(mask, *limit_v), zero);
  *mask_out = mask;

  filt = _mm_and_si128(_mm_subs_epi8(ps1ps0_lo, qs1qs0_lo), hev);
  filt = _mm_adds_epi8(filt, d);
  filt = _mm_adds_epi8(filt, d);
  filt = _mm_adds_epi8(filt, d);
  filt = _mm_and_si128(filt, mask);

  // Only low 8 bytes of filt hold valid edge results.
  f1_8 = _mm_adds_epi8(filt, t4);
  f2_8 = _mm_adds_epi8(filt, t3);
  f1_16 = _mm_srai_epi16(_mm_cvtepi8_epi16(f1_8), 3);
  f2_16 = _mm_srai_epi16(_mm_cvtepi8_epi16(f2_8), 3);
  delta0_8 = _mm_packs_epi16(f2_16, _mm_sub_epi16(zero, f1_16));
  *qp0_out =
      _mm_xor_si128(_mm_adds_epi8(_mm_xor_si128(qp0, t80), delta0_8), t80);

  fo_16 = _mm_srai_epi16(_mm_add_epi16(f1_16, t1_16), 1);
  fo_8 =
      _mm_andnot_si128(hev, _mm_packs_epi16(fo_16, _mm_sub_epi16(zero, fo_16)));
  *qp1_out = _mm_xor_si128(_mm_adds_epi8(_mm_xor_si128(qp1, t80), fo_8), t80);
}

static INLINE void lpf_filter8_8_avx2(const __m128i *qp /*qp[4]*/,
                                      const __m128i *thresh_v,
                                      const __m128i *limit_v,
                                      const __m128i *blimit_v,
                                      __m128i *const qp_out /*qp_out[3]*/) {
  const __m128i zero128 = _mm_setzero_si128();
  const __m128i one128 = _mm_set1_epi8(1);
  const __m128i four16 = _mm_set1_epi16(4);
  __m128i mask, max_p1p0, qp0_f4, qp1_f4, flat;
  __m128i p0, p1, p2, p3, q0, q1, q2, q3;
  __m128i sum_p012, sum_q012, sp, sq, p3_x2, q3_x2;
  __m128i fp0, fq0, fp1, fq1, fp2, fq2;

  lpf_filter4_8_avx2(qp, thresh_v, limit_v, blimit_v, &mask, &max_p1p0, &qp0_f4,
                     &qp1_f4);

  flat = _mm_max_epu8(abs_diff_u8_sse2(qp[2], qp[0]),
                      abs_diff_u8_sse2(qp[3], qp[0]));
  flat = _mm_max_epu8(flat, _mm_shuffle_epi32(flat, 0x4E));
  flat = _mm_max_epu8(flat, max_p1p0);
  flat = _mm_cmpeq_epi8(_mm_subs_epu8(flat, one128), zero128);
  flat = _mm_and_si128(flat, mask);

  p0 = _mm_unpacklo_epi8(qp[0], zero128);
  p1 = _mm_unpacklo_epi8(qp[1], zero128);
  p2 = _mm_unpacklo_epi8(qp[2], zero128);
  p3 = _mm_unpacklo_epi8(qp[3], zero128);
  q0 = _mm_unpackhi_epi8(qp[0], zero128);
  q1 = _mm_unpackhi_epi8(qp[1], zero128);
  q2 = _mm_unpackhi_epi8(qp[2], zero128);
  q3 = _mm_unpackhi_epi8(qp[3], zero128);

  sum_p012 = _mm_add_epi16(p0, _mm_add_epi16(p1, p2));
  sum_q012 = _mm_add_epi16(q0, _mm_add_epi16(q1, q2));
  sp = _mm_add_epi16(four16, _mm_add_epi16(sum_p012, sum_q012));
  sq = sp;

  fp0 = _mm_srli_epi16(_mm_add_epi16(sp, _mm_add_epi16(p3, p0)), 3);
  fq0 = _mm_srli_epi16(_mm_add_epi16(sq, _mm_add_epi16(q3, q0)), 3);
  sp = _mm_sub_epi16(sp, q2);
  sq = _mm_sub_epi16(sq, p2);
  p3_x2 = _mm_add_epi16(p3, p3);
  q3_x2 = _mm_add_epi16(q3, q3);
  fp1 = _mm_srli_epi16(_mm_add_epi16(sp, _mm_add_epi16(p3_x2, p1)), 3);
  fq1 = _mm_srli_epi16(_mm_add_epi16(sq, _mm_add_epi16(q3_x2, q1)), 3);
  sp = _mm_sub_epi16(sp, q1);
  sq = _mm_sub_epi16(sq, p1);
  fp2 = _mm_srli_epi16(
      _mm_add_epi16(sp, _mm_add_epi16(_mm_add_epi16(p3_x2, p3), p2)), 3);
  fq2 = _mm_srli_epi16(
      _mm_add_epi16(sq, _mm_add_epi16(_mm_add_epi16(q3_x2, q3), q2)), 3);

  qp_out[0] = _mm_blendv_epi8(qp0_f4, _mm_packus_epi16(fp0, fq0), flat);
  qp_out[1] = _mm_blendv_epi8(qp1_f4, _mm_packus_epi16(fp1, fq1), flat);
  qp_out[2] = _mm_blendv_epi8(qp[2], _mm_packus_epi16(fp2, fq2), flat);
}

void vpx_lpf_horizontal_8_avx2(uint8_t *s, int pitch, const uint8_t *blimit,
                               const uint8_t *limit, const uint8_t *thresh) {
  assert(s != NULL);
  assert(blimit != NULL);
  assert(limit != NULL);
  assert(thresh != NULL);

  {
    const __m128i thresh_v = _mm_set1_epi8((char)*thresh);
    const __m128i limit_v = _mm_set1_epi8((char)*limit);
    const __m128i blimit_v = _mm_set1_epi8((char)*blimit);
    __m128i qp[4], qp_out[3];
    int k;

    for (k = 0; k < 4; ++k) {
      qp[k] = _mm_unpacklo_epi64(
          _mm_loadl_epi64((const __m128i *)(s - (k + 1) * pitch)),
          _mm_loadl_epi64((const __m128i *)(s + k * pitch)));
    }

    lpf_filter8_8_avx2(qp, &thresh_v, &limit_v, &blimit_v, qp_out);

    for (k = 0; k < 3; ++k) {
      _mm_storel_epi64((__m128i *)(s - (k + 1) * pitch), qp_out[k]);
      _mm_storel_epi64((__m128i *)(s + k * pitch),
                       _mm_srli_si128(qp_out[k], 8));
    }
  }
}

// Transposes 16 rows x 16 bytes using 8 YMM registers.
static INLINE void transpose_8bit_16x16_avx2(const uint8_t *src, int in_p,
                                             uint8_t *dst, int out_p) {
  __m256i y[8], a[8], b[8], c[8];
  int r;
  for (r = 0; r < 8; ++r) {
    y[r] = pack_m128i_avx2(
        _mm_loadu_si128((const __m128i *)(src + r * in_p)),
        _mm_loadu_si128((const __m128i *)(src + (r + 8) * in_p)));
  }

  a[0] = _mm256_unpacklo_epi8(y[0], y[1]);
  a[1] = _mm256_unpacklo_epi8(y[2], y[3]);
  a[2] = _mm256_unpacklo_epi8(y[4], y[5]);
  a[3] = _mm256_unpacklo_epi8(y[6], y[7]);
  a[4] = _mm256_unpackhi_epi8(y[0], y[1]);
  a[5] = _mm256_unpackhi_epi8(y[2], y[3]);
  a[6] = _mm256_unpackhi_epi8(y[4], y[5]);
  a[7] = _mm256_unpackhi_epi8(y[6], y[7]);

  b[0] = _mm256_unpacklo_epi16(a[0], a[1]);
  b[1] = _mm256_unpacklo_epi16(a[2], a[3]);
  b[2] = _mm256_unpackhi_epi16(a[0], a[1]);
  b[3] = _mm256_unpackhi_epi16(a[2], a[3]);
  b[4] = _mm256_unpacklo_epi16(a[4], a[5]);
  b[5] = _mm256_unpacklo_epi16(a[6], a[7]);
  b[6] = _mm256_unpackhi_epi16(a[4], a[5]);
  b[7] = _mm256_unpackhi_epi16(a[6], a[7]);

  c[0] = _mm256_permute4x64_epi64(_mm256_unpacklo_epi32(b[0], b[1]), 0xD8);
  c[1] = _mm256_permute4x64_epi64(_mm256_unpackhi_epi32(b[0], b[1]), 0xD8);
  c[2] = _mm256_permute4x64_epi64(_mm256_unpacklo_epi32(b[2], b[3]), 0xD8);
  c[3] = _mm256_permute4x64_epi64(_mm256_unpackhi_epi32(b[2], b[3]), 0xD8);
  c[4] = _mm256_permute4x64_epi64(_mm256_unpacklo_epi32(b[4], b[5]), 0xD8);
  c[5] = _mm256_permute4x64_epi64(_mm256_unpackhi_epi32(b[4], b[5]), 0xD8);
  c[6] = _mm256_permute4x64_epi64(_mm256_unpacklo_epi32(b[6], b[7]), 0xD8);
  c[7] = _mm256_permute4x64_epi64(_mm256_unpackhi_epi32(b[6], b[7]), 0xD8);

  for (r = 0; r < 8; ++r) {
    _mm_storeu_si128((__m128i *)(dst + (2 * r) * out_p),
                     _mm256_castsi256_si128(c[r]));
    _mm_storeu_si128((__m128i *)(dst + (2 * r + 1) * out_p),
                     _mm256_extracti128_si256(c[r], 1));
  }
}

void vpx_lpf_vertical_16_dual_avx2(uint8_t *s, int pitch, const uint8_t *blimit,
                                   const uint8_t *limit,
                                   const uint8_t *thresh) {
  assert(s != NULL);
  assert(blimit != NULL);
  assert(limit != NULL);
  assert(thresh != NULL);

  {
    DECLARE_ALIGNED(32, uint8_t, t_dst[16 * 16]);
    transpose_8bit_16x16_avx2(s - 8, pitch, t_dst, 16);
    vpx_lpf_horizontal_16_dual_avx2(t_dst + 8 * 16, 16, blimit, limit, thresh);
    transpose_8bit_16x16_avx2(t_dst, 16, s - 8, pitch);
  }
}

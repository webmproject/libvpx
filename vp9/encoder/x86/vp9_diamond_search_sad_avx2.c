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
#include <stdint.h>

#include "./vp9_rtcd.h"
#include "vp9/common/vp9_entropymv.h"
#include "vp9/encoder/vp9_cost.h"
#include "vp9/encoder/vp9_encoder.h"
#include "vp9/encoder/vp9_mcomp.h"
#include "vpx_ports/bitops.h"
#include "vpx_ports/mem.h"

#ifdef __GNUC__
#define LIKELY(v) __builtin_expect(!!(v), 1)
#else
#define LIKELY(v) (v)
#endif

static INLINE int_mv pack_int_mv(int16_t row, int16_t col) {
  int_mv result;
  result.as_mv.row = row;
  result.as_mv.col = col;
  return result;
}

static INLINE __m128i compute_cost_avx2(__m128i v_diff, __m128i v_comp,
                                        const __m128i *v_joint_table,
                                        const __m128i *v_spb,
                                        const __m128i *v_round) {
  /* MV is {int16_t row; int16_t col;}: row != 0 sets bit 1, col != 0 sets
   * bit 0 after shifting high 16 bits down. vpermilps uses bits [1:0]. */
  const __m128i v_is_zero = _mm_cmpeq_epi16(v_diff, _mm_setzero_si128());
  const __m128i v_bits =
      _mm_andnot_si128(v_is_zero, _mm_set1_epi32(0x00010002));
  const __m128i v_jidx = _mm_or_si128(v_bits, _mm_srli_epi32(v_bits, 16));
  const __m128i v_jcost = _mm_castps_si128(
      _mm_permutevar_ps(_mm_castsi128_ps(*v_joint_table), v_jidx));
  __m128i v_cost = _mm_add_epi32(v_comp, v_jcost);
  v_cost = _mm_mullo_epi32(v_cost, *v_spb);
  v_cost = _mm_add_epi32(v_cost, *v_round);
  return _mm_srli_epi32(v_cost, VP9_PROB_COST_SHIFT);
}

static INLINE void eval_4_sites_all_in(
    const uint8_t *what, int what_stride, int in_what_stride,
    const vp9_sad_fn_ptr_t *sad_fn_ptr, const uint8_t *best_address,
    const MV *ss_mv_grp, const intptr_t *ss_os_grp, __m128i v_these_mv,
    __m128i vfcmv, __m128i v_comp, const __m128i *v_joint_table,
    const __m128i *v_spb, const __m128i *v_round, int step_row, int step_col,
    unsigned int *best_sad, int *new_best_row, int *new_best_col,
    const uint8_t **new_best_address, int *moved) {
  DECLARE_ALIGNED(16, unsigned int, sad_array[4]);
  const uint8_t *const block_offset[4] = {
    best_address + ss_os_grp[0],
    best_address + ss_os_grp[1],
    best_address + ss_os_grp[2],
    best_address + ss_os_grp[3],
  };
  const __m128i v_diff = _mm_sub_epi16(v_these_mv, vfcmv);
  const __m128i v_cost =
      compute_cost_avx2(v_diff, v_comp, v_joint_table, v_spb, v_round);
  __m128i v_sad, v_min;
  unsigned int local_best_sad;

  sad_fn_ptr->sdx4df(what, what_stride, block_offset, in_what_stride,
                     sad_array);

  v_sad = _mm_add_epi32(_mm_load_si128((const __m128i *)sad_array), v_cost);
  v_min =
      _mm_min_epu32(v_sad, _mm_shuffle_epi32(v_sad, _MM_SHUFFLE(1, 0, 3, 2)));
  v_min =
      _mm_min_epu32(v_min, _mm_shuffle_epi32(v_min, _MM_SHUFFLE(2, 3, 0, 1)));
  local_best_sad = (unsigned int)_mm_cvtsi128_si32(v_min);

  if (local_best_sad < *best_sad) {
    const unsigned int eq_mask = (unsigned int)_mm_movemask_ps(
        _mm_castsi128_ps(_mm_cmpeq_epi32(v_sad, v_min)));
    const int idx = get_lsb(eq_mask);
    *best_sad = local_best_sad;
    *new_best_row = step_row + ss_mv_grp[idx].row;
    *new_best_col = step_col + ss_mv_grp[idx].col;
    *new_best_address = block_offset[idx];
    *moved = 1;
  }
}

int vp9_diamond_search_sad_avx2(const MACROBLOCK *x,
                                const search_site_config *cfg, MV *ref_mv,
                                uint32_t start_mv_sad, MV *best_mv,
                                int search_param, int sad_per_bit, int *num00,
                                const vp9_sad_fn_ptr_t *sad_fn_ptr,
                                const MV *center_mv) {
  const MACROBLOCKD *const xd = &x->e_mbd;
  const uint8_t *const what = x->plane[0].src.buf;
  const int what_stride = x->plane[0].src.stride;
  const int in_what_stride = xd->plane[0].pre[0].stride;
  const int row_min = x->mv_limits.row_min;
  const int row_max = x->mv_limits.row_max;
  const int col_min = x->mv_limits.col_min;
  const int col_max = x->mv_limits.col_max;
  const __m128i v_max_mv = _mm_set1_epi32(
      (int)pack_int_mv((int16_t)row_max, (int16_t)col_max).as_int);
  const __m128i v_min_mv = _mm_set1_epi32(
      (int)pack_int_mv((int16_t)row_min, (int16_t)col_min).as_int);
  const __m128i v_spb = _mm_set1_epi32(sad_per_bit);
  const __m128i v_round = _mm_set1_epi32(1 << (VP9_PROB_COST_SHIFT - 1));
  const __m128i v_joint_table =
      _mm_loadu_si128((const __m128i *)x->nmvjointsadcost);
  const int *const cost0 = x->nmvsadcost[0];
  const int *const cost1 = x->nmvsadcost[1];

  const MV *const ss_mv = &cfg->ss_mv[cfg->searches_per_step * search_param];
  const intptr_t *const ss_os =
      &cfg->ss_os[cfg->searches_per_step * search_param];
  const int tot_steps = cfg->total_steps - search_param;

  const int fcenter_row = center_mv->row >> 3;
  const int fcenter_col = center_mv->col >> 3;
  const __m128i vfcmv = _mm_set1_epi32(
      (int)pack_int_mv((int16_t)fcenter_row, (int16_t)fcenter_col).as_int);

  int best_row = ref_mv->row;
  int best_col = ref_mv->col;
  const uint8_t *const in_what =
      xd->plane[0].pre[0].buf + best_row * in_what_stride + best_col;
  const uint8_t *best_address = in_what;
  __m128i v_bmv = _mm_set1_epi32(
      (int)pack_int_mv((int16_t)best_row, (int16_t)best_col).as_int);
  unsigned int best_sad = start_mv_sad;
  int i, step;

  /* VP9 mv_limits fit inside (INT16_MIN, INT16_MAX), so _mm_adds_epi16
   * saturation cannot falsely satisfy the inclusive bounds check. */
  assert(row_min > INT16_MIN && row_max < INT16_MAX);
  assert(col_min > INT16_MIN && col_max < INT16_MAX);
  assert(row_min <= row_max && col_min <= col_max);
  assert(tot_steps <= 0 || cfg->searches_per_step == 4 ||
         cfg->searches_per_step == 8);

  *num00 = 0;

  for (i = 0, step = 0; step < tot_steps; step++, i += cfg->searches_per_step) {
    const __m128i v_ss_mv0 = _mm_loadu_si128((const __m128i *)&ss_mv[i]);
    const __m128i v_these_mv0 = _mm_adds_epi16(v_bmv, v_ss_mv0);
    const __m128i v_clamp0 =
        _mm_max_epi16(_mm_min_epi16(v_these_mv0, v_max_mv), v_min_mv);
    const int mask0 = _mm_movemask_ps(
        _mm_castsi128_ps(_mm_cmpeq_epi32(v_these_mv0, v_clamp0)));

    int new_best_row = best_row;
    int new_best_col = best_col;
    const uint8_t *new_best_address = best_address;
    int moved = 0;

#ifndef NDEBUG
    {
      int k;
      assert(ss_mv[i].col == 0 && ss_mv[i + 1].col == 0 &&
             ss_mv[i + 2].row == 0 && ss_mv[i + 3].row == 0);
      for (k = 4; k < cfg->searches_per_step; ++k) {
        assert(ss_mv[i + k].row == ss_mv[i + ((k - 4) >> 1)].row &&
               ss_mv[i + k].col == ss_mv[i + 2 + ((k - 4) & 1)].col);
      }
    }
#endif

    if (LIKELY(mask0 == 0xf)) {
      const int dr = best_row - fcenter_row;
      const int dc = best_col - fcenter_col;

      assert(dr + ss_mv[i].row >= -MV_MAX && dr + ss_mv[i].row < MV_MAX);
      assert(dr + ss_mv[i + 1].row >= -MV_MAX &&
             dr + ss_mv[i + 1].row < MV_MAX);
      assert(dr >= -MV_MAX && dr < MV_MAX);
      assert(dc + ss_mv[i + 2].col >= -MV_MAX &&
             dc + ss_mv[i + 2].col < MV_MAX);
      assert(dc + ss_mv[i + 3].col >= -MV_MAX &&
             dc + ss_mv[i + 3].col < MV_MAX);
      assert(dc >= -MV_MAX && dc < MV_MAX);

      {
        const int cr0 = cost0[dr + ss_mv[i].row];
        const int cr1 = cost0[dr + ss_mv[i + 1].row];
        const int cr_cur = cost0[dr];
        const int cc2 = cost1[dc + ss_mv[i + 2].col];
        const int cc3 = cost1[dc + ss_mv[i + 3].col];
        const int cc_cur = cost1[dc];
        const __m128i v_comp0 = _mm_set_epi32(cr_cur + cc3, cr_cur + cc2,
                                              cr1 + cc_cur, cr0 + cc_cur);

        eval_4_sites_all_in(what, what_stride, in_what_stride, sad_fn_ptr,
                            best_address, &ss_mv[i], &ss_os[i], v_these_mv0,
                            vfcmv, v_comp0, &v_joint_table, &v_spb, &v_round,
                            best_row, best_col, &best_sad, &new_best_row,
                            &new_best_col, &new_best_address, &moved);

        if (cfg->searches_per_step == 8) {
          const __m128i v_ss_mv1 =
              _mm_loadu_si128((const __m128i *)&ss_mv[i + 4]);
          const __m128i v_these_mv1 = _mm_adds_epi16(v_bmv, v_ss_mv1);
          const __m128i v_comp1 =
              _mm_set_epi32(cr1 + cc3, cr1 + cc2, cr0 + cc3, cr0 + cc2);

          eval_4_sites_all_in(
              what, what_stride, in_what_stride, sad_fn_ptr, best_address,
              &ss_mv[i + 4], &ss_os[i + 4], v_these_mv1, vfcmv, v_comp1,
              &v_joint_table, &v_spb, &v_round, best_row, best_col, &best_sad,
              &new_best_row, &new_best_col, &new_best_address, &moved);
        }
      }
    } else {
      /* O(1) skip when all cardinal (and therefore diagonal) sites are OOB. */
      const int all_out = (best_row + ss_mv[i].row < row_min) &&
                          (best_row + ss_mv[i + 1].row > row_max) &&
                          (best_col + ss_mv[i + 2].col < col_min) &&
                          (best_col + ss_mv[i + 3].col > col_max);
      if (!all_out) {
        const MV fcenter_mv_scalar = { (int16_t)fcenter_row,
                                       (int16_t)fcenter_col };
        int j;
        for (j = 0; j < cfg->searches_per_step; ++j) {
          const int r = best_row + ss_mv[i + j].row;
          const int c = best_col + ss_mv[i + j].col;
          if (c >= col_min && c <= col_max && r >= row_min && r <= row_max) {
            const MV this_mv = { (int16_t)r, (int16_t)c };
            const uint8_t *const check_here = best_address + ss_os[i + j];
            unsigned int thissad =
                sad_fn_ptr->sdf(what, what_stride, check_here, in_what_stride);
            if (thissad < best_sad) {
              thissad +=
                  mvsad_err_cost(x, &this_mv, &fcenter_mv_scalar, sad_per_bit);
              if (thissad < best_sad) {
                best_sad = thissad;
                new_best_row = r;
                new_best_col = c;
                new_best_address = check_here;
                moved = 1;
              }
            }
          }
        }
      }
    }

    if (moved) {
      best_row = new_best_row;
      best_col = new_best_col;
      best_address = new_best_address;
      v_bmv = _mm_set1_epi32(
          (int)pack_int_mv((int16_t)best_row, (int16_t)best_col).as_int);
    } else if (best_address == in_what) {
      (*num00)++;
    }
  }

  best_mv->row = (int16_t)best_row;
  best_mv->col = (int16_t)best_col;
  return (int)best_sad;
}

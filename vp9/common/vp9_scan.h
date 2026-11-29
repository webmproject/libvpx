/*
 *  Copyright (c) 2013 The WebM project authors. All Rights Reserved.
 *
 *  Use of this source code is governed by a BSD-style license
 *  that can be found in the LICENSE file in the root of the source
 *  tree. An additional intellectual property rights grant can be found
 *  in the file PATENTS.  All contributing project authors may
 *  be found in the AUTHORS file in the root of the source tree.
 */

#ifndef VPX_VP9_COMMON_VP9_SCAN_H_
#define VPX_VP9_COMMON_VP9_SCAN_H_

#include "vpx/vpx_integer.h"
#include "vpx_ports/compiler_attributes.h"
#include "vpx_ports/mem.h"

#include "vp9/common/vp9_enums.h"
#include "vp9/common/vp9_blockd.h"

#ifdef __cplusplus
extern "C" {
#endif

#define MAX_NEIGHBORS 2
#define MAX_SCAN_VALUE 1024

// This is verified by test/vp9_scan_test.cc.
#define ASSUME_VALID_SCAN_VALUE(i) VPX_ASSUME(0 <= (i) && (i) < MAX_SCAN_VALUE)

typedef struct ScanOrder {
  const int16_t *scan;
  const int16_t *iscan;
  const int16_t *neighbors;
} ScanOrder;

extern const ScanOrder vp9_default_scan_orders[TX_SIZES];
extern const ScanOrder vp9_scan_orders[TX_SIZES][TX_TYPES];

// The return value is at most the maximum value in token_cache.
// If N is the maximum value in token_cache, the function returns
// (1 + val1 + val2) >> 1, where val1 and val2 are at most N.
// The result of this expression is also at most N.
static INLINE int get_coef_context(const int16_t *neighbors,
                                   const uint8_t *token_cache, int c) {
  const int n0 = neighbors[MAX_NEIGHBORS * c + 0];
  const int n1 = neighbors[MAX_NEIGHBORS * c + 1];
  ASSUME_VALID_SCAN_VALUE(n0);
  ASSUME_VALID_SCAN_VALUE(n1);
  return (1 + token_cache[n0] + token_cache[n1]) >> 1;
}

static INLINE const ScanOrder *get_scan(const MACROBLOCKD *xd, TX_SIZE tx_size,
                                        PLANE_TYPE type, int block_idx) {
  const MODE_INFO *const mi = xd->mi[0];
  VPX_ASSUME(tx_size < TX_SIZES);

  if (is_inter_block(mi) || type != PLANE_TYPE_Y || xd->lossless) {
    return &vp9_default_scan_orders[tx_size];
  } else {
    const PREDICTION_MODE mode = get_y_mode(mi, block_idx);
    VPX_ASSUME(mode < INTRA_MODES);
    const TX_TYPE tx_type = intra_mode_to_tx_type_lookup[mode];
    VPX_ASSUME(tx_type < TX_TYPES);
    return &vp9_scan_orders[tx_size][tx_type];
  }
}

#ifdef __cplusplus
}  // extern "C"
#endif

#endif  // VPX_VP9_COMMON_VP9_SCAN_H_

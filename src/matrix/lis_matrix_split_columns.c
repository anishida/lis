/* Split-triangular arrays from a matrix stored by columns. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#else
#ifdef HAVE_CONFIG_WIN_H
#include "lis_config_win.h"
#endif
#endif
#include <stdint.h>
#include <string.h>
#include "lislib.h"
#include "lis_matrix_split_view.h"

#undef __FUNC__
#define __FUNC__ "lis_split_triangular_from_columns"
#define SC_INDEX int32_t
#define SC_OUT LIS_SPLIT_TRIANGULAR_COLUMNS_I32
#define SC_NAME(name) name##_i32
#include "lis_matrix_split_columns.inc"
#undef SC_INDEX
#undef SC_OUT
#undef SC_NAME
#define SC_INDEX int64_t
#define SC_OUT LIS_SPLIT_TRIANGULAR_COLUMNS_I64
#define SC_NAME(name) name##_i64
#include "lis_matrix_split_columns.inc"

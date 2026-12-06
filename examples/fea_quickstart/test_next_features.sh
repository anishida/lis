#!/usr/bin/env bash
# Detect advertised native declarations independently of fea_next --list.
# Compile/link failures for advertised APIs are hard failures, not skips.
set -euo pipefail
cd "$(dirname "$0")/../.."
flags=()
profiles=()
enable() {
    local header="$1" symbol="$2" macro="$3"
    shift 3
    if grep -Eq "[[:space:]]${symbol}[[:space:]]*\(" "$header"; then
        flags+=("-D${macro}")
        profiles+=("$@")
    fi
}
enable include/lis_matrix_split_view.h lis_matrix_create_split_triangular_csr_real64 FEA_NEXT_SPLIT split-import
enable include/lis.h lis_structural_reuse_create FEA_NEXT_STRUCTURAL sequence-structural
enable include/lis.h lis_csr_affine_create FEA_NEXT_AFFINE parametric-csr
enable include/lis.h lis_solve_ruiz FEA_NEXT_RUIZ ruiz-general ruiz-spd
enable include/lis.h lis_solve_fallback FEA_NEXT_FALLBACK fallback-native
enable include/lis.h lis_precon_create_mfamg_grouped FEA_NEXT_GROUPED vector-amg-grouped
echo "Advertised native profiles: ${profiles[*]:-(none)}"
if [[ "${FEA_NEXT_REQUIRE_ALL:-0}" == 1 && ${#profiles[@]} != 7 ]]; then
    echo "Expected all seven optional native profiles" >&2
    exit 1
fi
# The caller supplies -fopenmp on an OpenMP library build.
./libtool --tag=CC --mode=link cc "$@" -DHAVE_CONFIG_H -I. -Iinclude -O2 -g -Wall -Wextra -Werror \
    "${flags[@]}" examples/fea_quickstart/fea_next.c src/liblis.la -lm -o examples/fea_quickstart/fea_next
FEA_NEXT_EXPECT="${profiles[*]}" python3 examples/fea_quickstart/test_next.py

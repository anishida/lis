#!/usr/bin/env bash
# Invoke with a built testompblocks and a fresh scratch directory.
set -euo pipefail
exe=$(realpath "$1")
out=$(realpath "$2")
export OMP_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
export LIS_OPENCL=0
export OMP_NUM_THREADS=1
for bad in -1 1.5 1e3 1x 9223372036854775808 18446744073709551616; do
    rc=0; "$exe" --init-only -omp_block_size "$bad" || rc=$?
    [[ $rc == 2 ]] || { echo "invalid block size not rejected cleanly: $bad (rc=$rc)" >&2; exit 1; }
done
rc=0; "$exe" --init-only -omp_block_size || rc=$?
[[ $rc == 2 ]] || { echo "missing block size not rejected cleanly (rc=$rc)" >&2; exit 1; }
rc=0; "$exe" --init-only -omp_block_size 0 -omp_block_size 1 || rc=$?
[[ $rc == 2 ]] || { echo "duplicate block size not rejected cleanly (rc=$rc)" >&2; exit 1; }
"$exe" --init-only -omp_block_size 0
"$exe" --option-only -omp_block_size 0
if [[ ${3:-openmp} == serial ]]; then
    rc=0; "$exe" --init-only -omp_block_size 1024 || rc=$?
    [[ $rc == 2 ]] || { echo "positive block size not rejected cleanly (rc=$rc)" >&2; exit 1; }
    "$exe" "$out/serial.bin" 40 cg ssor -omp_block_size 0
    printf 'PASS: serial fixed-block initialization guards and legacy solve\n'
    exit 0
fi
"$exe" --init-only -omp_block_size 1024
"$exe" --option-only -omp_block_size 127
# Exact result comparison across independent processes.
# Full 40k model in the release build; smaller for instrumented and INT64 CI.
side=${4:-200}
block=${5:-1024}
echo "Main test: n=$((side*side)), B=$block, logical blocks=$(((side*side+block-1)/block))"
for profile in 'cg jacobi' 'cg ssor' 'cg ilu' 'fgmres iluc' 'fgmres ilut' 'fgmres ilut-ras'; do
    read -r method precon <<<"$profile"
    for t in 1 2 4 8 16; do
        OMP_NUM_THREADS=$t "$exe" "$out/$precon-$t.bin" "$side" "$method" "$precon" -omp_block_size "$block"
        cmp "$out/$precon-1.bin" "$out/$precon-$t.bin"
    done
    OMP_THREAD_LIMIT=2 OMP_NUM_THREADS=16 "$exe" "$out/$precon-limited.bin" "$side" "$method" "$precon" -omp_block_size "$block"
    cmp "$out/$precon-1.bin" "$out/$precon-limited.bin"
    echo "BITWISE PASS: $profile, 1/2/4/8/16 and limited team"
done
# B=1 exercises multiple reduction batches; B>n tests the single-block case.
for b in 1 127 20000; do
    for t in 1 4; do
        OMP_NUM_THREADS=$t "$exe" "$out/edge-$b-$t.bin" 40 cg ssor -omp_block_size "$b"
    done
    cmp "$out/edge-$b-1.bin" "$out/edge-$b-4.bin"
done
for method in bicg bicgstab gmres; do
    for t in 1 4; do
        OMP_NUM_THREADS=$t "$exe" "$out/$method-$t.bin" 40 "$method" ssor -omp_block_size 127
    done
    cmp "$out/$method-1.bin" "$out/$method-4.bin"
done
# An explicit zero must behave like omission, and the partition option must
# not be a no-op (SSOR with B=127 differs from a full single block).
OMP_NUM_THREADS=1 "$exe" "$out/default.bin" 40 cg ssor
OMP_NUM_THREADS=1 "$exe" "$out/zero.bin" 40 cg ssor -omp_block_size 0
cmp "$out/default.bin" "$out/zero.bin"
if cmp -s "$out/default.bin" "$out/edge-127-1.bin"; then
    echo 'fixed-block mode had no effect on SSOR' >&2; exit 1
fi
OMP_NUM_THREADS=4 OMP_DYNAMIC=TRUE "$exe" "$out/dynamic.bin" 40 cg ssor -omp_block_size 127
cmp "$out/edge-127-1.bin" "$out/dynamic.bin"
# Unqualified solver/preconditioner combinations fail explicitly.
LIS_TEST_UNSUPPORTED=1 "$exe" "$out/unsupported.bin" 40 cg ilut -omp_block_size 127 -ilutp 1
LIS_TEST_UNSUPPORTED=1 "$exe" "$out/unsupported.bin" 40 cg ilu -omp_block_size 127 -adds true
LIS_TEST_UNSUPPORTED=1 "$exe" "$out/unsupported.bin" 40 cg ilu -omp_block_size 127 -storage bsr
LIS_TEST_UNSUPPORTED=1 "$exe" "$out/unsupported.bin" 40 cg ilu -omp_block_size 127 -f quad
LIS_TEST_UNSUPPORTED=1 "$exe" "$out/unsupported.bin" 40 cg ilu -omp_block_size 127 -scale jacobi
LIS_TEST_UNSUPPORTED=1 "$exe" "$out/unsupported.bin" 40 cg ilu -omp_block_size 127 -scale symm_diag
LIS_TEST_EIGEN_UNSUPPORTED=1 "$exe" "$out/unsupported.bin" 40 cg ilu -omp_block_size 127
printf '\nPASS: OpenMP fixed-block reproducibility and guards\n'

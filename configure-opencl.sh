#!/bin/sh
# Configure an in-tree OpenCL build from a source snapshot. Generated
# Autotools files in Git archives may be older than configure.ac.
set -eu
cd "$(dirname "$0")"
for arg do
    case "$arg" in
        --disable-opencl|--disable-opencl=*|--enable-opencl=no|--srcdir|--srcdir=*|--no-create|--no-recursion|--help*|--version|-h|-V)
            echo "configure-opencl.sh: incompatible option: $arg" >&2
            exit 1 ;;
    esac
done
command -v autoreconf >/dev/null 2>&1 || {
    echo "configure-opencl.sh: Autotools autoreconf is required for a Git snapshot" >&2
    exit 1
}
autoreconf -fi
# Do not accept the old configure behavior of warning and continuing.
./configure "$@" --enable-opencl --enable-option-checking=fatal
if ! grep -Eq '^#define[[:space:]]+LIS_ENABLE_OPENCL[[:space:]]+1([[:space:]]|$)' include/lis_config.h; then
    echo "configure-opencl.sh: generated configuration has no OpenCL backend" >&2
    exit 1
fi
echo "OpenCL backend enabled in include/lis_config.h (runtime still needs a compatible device)."

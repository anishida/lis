#!/bin/sh
# Compile and link outside the source/build trees using only installed LIS
# flags. The two consumers check the ABI (including OpenMP), a solve, and
# the public managed real64 API. Expects a real-double installed build.
set -eu

if test "$#" -ne 2; then
    echo "Usage: $0 library-name expected-openmp(0|1)" >&2
    exit 2
fi
expected_library=$1
expected_openmp=$2
case "$expected_openmp" in
    0|1) ;;
    *) echo "Invalid expected OpenMP mode" >&2; exit 2 ;;
esac
root=$(CDPATH= cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
trap 'exit 1' HUP INT TERM
cd "$tmp"

: "${CC:=cc}"
: "${PKG_CONFIG:=pkg-config}"
$PKG_CONFIG --exists lis
# Check the actual -l name, even if another variant exists on the system.
case " $($PKG_CONFIG --libs-only-l lis) " in
    *" -l$expected_library "*) ;;
    *) echo "Wrong installed LIS linker flags: $($PKG_CONFIG --libs lis)" >&2; exit 1 ;;
esac
if test "$expected_library" != lis; then
    case " $($PKG_CONFIG --libs-only-l lis) " in
        *" -llis "*) echo "Unexpected unsuffixed LIS library" >&2; exit 1 ;;
    esac
fi

# Check the client mode explicitly as well as against the linked library.
cat > openmp-mode.c <<'EOF'
#ifdef _OPENMP
# define CLIENT_OPENMP 1
#else
# define CLIENT_OPENMP 0
#endif
#if CLIENT_OPENMP != EXPECT_OPENMP
# error installed LIS flags select the wrong OpenMP mode
#endif
EOF
# The conventional pkg-config command substitutions intentionally split
# compiler and linker flags into separate arguments.
$CC $($PKG_CONFIG --cflags lis) -DEXPECT_OPENMP="$expected_openmp" \
    -c openmp-mode.c -o openmp-mode.o
$CC -std=c99 $($PKG_CONFIG --cflags lis) -c "$root/test/testabi.c" -o abi.o
$CC abi.o $($PKG_CONFIG --libs lis) -o abi
./abi
$CC -std=c99 $($PKG_CONFIG --cflags lis) \
    -c "$root/examples/fea_embedding/embedding_real64.c" -o embedding.o
$CC embedding.o $($PKG_CONFIG --libs lis) -o embedding
./embedding
echo "Installed LIS pkg-config consumer PASS"

#!/usr/bin/env python3
"""Optional offline SPIR-V builder; not part of configure or make.

Use a matched Clang/llvm-spirv installation and spirv-val. The output
contains the exact embedded source fingerprint and a validated module.
It is an explicitly trusted input to LIS_OPENCL_SPIRV, not a signed cache.
"""
import argparse
import json
from pathlib import Path
import struct
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
HEADER = ROOT / "src/matvec/lis_opencl_kernels.h"


def extract(header, precision="fp64"):
    marker = "static const char lis_opencl_fp32_source[] =" if precision == "fp32" else "static const char lis_opencl_csr_source[] ="
    start = header.index(marker) + len(marker)
    parts = []
    for line in header[start:].splitlines():
        line = line.strip()
        if not line:
            continue
        if not line.startswith('"'):
            raise ValueError("unexpected embedded source layout")
        last = line.endswith(";")
        if last:
            line = line[:-1]
        parts.append(json.loads(line))
        if last:
            break
    else:
        raise ValueError("missing embedded source terminator")
    source = "".join(parts).encode("ascii")
    if not source or b"__kernel void csr_spmv(" not in source:
        raise ValueError("missing CSR kernel")
    return source


def fingerprint(source):
    value = 2166136261
    for byte in source:
        value = ((value ^ byte) * 16777619) & 0xFFFFFFFF
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--clang", default="clang")
    parser.add_argument("--translator", default="llvm-spirv")
    parser.add_argument("--validator", default="spirv-val")
    parser.add_argument("--precision", choices=("fp64", "fp32"), default="fp64")
    parser.add_argument("--source-only", action="store_true",
                        help="extract exact OpenCL C instead of compiling IL")
    args = parser.parse_args()
    header = HEADER if args.precision == "fp64" else HEADER.with_name("lis_opencl_fp32.h")
    source = extract(header.read_text(encoding="utf-8"), args.precision)
    if args.source_only:
        args.output.write_bytes(source)
        return
    with tempfile.TemporaryDirectory(prefix="lis-spirv-") as directory:
        tmp = Path(directory)
        cl, bc, spv = (tmp / name for name in ("kernels.cl", "kernels.bc", "kernels.spv"))
        cl.write_bytes(source)
        subprocess.run([args.clang, "-target", "spir64-unknown-unknown",
                        "-x", "cl", "-cl-std=CL1.2", "-Xclang",
                        "-finclude-default-header", "-O2", "-emit-llvm", "-c",
                        str(cl), "-o", str(bc)], check=True)
        subprocess.run([args.translator, "--spirv-max-version=1.0",
                        str(bc), "-o", str(spv)], check=True)
        subprocess.run([args.validator, "--target-env", "opencl1.2", str(spv)],
                       check=True)
        module = spv.read_bytes()
        if len(module) < 20 or len(module) % 4 or len(module) + 12 > 16 * 1024 * 1024:
            raise ValueError("unexpected SPIR-V module length")
        if module[:4] != b"\x03\x02\x23\x07":
            raise ValueError("expected little-endian SPIR-V")
        args.output.write_bytes(b"LISSPV1\0" + struct.pack("<I", fingerprint(source)) + module)
        print(f"Generated {args.output}: {len(module)} IL bytes, source {fingerprint(source):08x}")


if __name__ == "__main__":
    main()

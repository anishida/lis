#!/bin/sh
# Refresh project-owned outputs only; preserve the tracked aclocal and libtool macro bundle.
set -eu
cd "$(dirname "$0")/.."
version() { "$1" --version | sed -n '1p'; }
[ "$(version autoconf)" = 'autoconf (GNU Autoconf) 2.72' ] || { echo 'Autoconf 2.72 required' >&2; exit 1; }
[ "$(version automake)" = 'automake (GNU automake) 1.18.1' ] || { echo 'Automake 1.18.1 required' >&2; exit 1; }
grep -Fxq '# generated automatically by aclocal 1.18.1 -*- Autoconf -*-' aclocal.m4
grep -Fq '# libtool (GNU libtool) 2.4.6' config/ltmain.sh
LC_ALL=C; export LC_ALL
autoconf -f
autoheader -f
automake

#!/bin/sh
#
# Let libtool drive nvcc
#
# libtool --mode=compile appends the host compiler's PIC flags, which nvcc only
# accepts when they are forwarded with -Xcompiler.
#
# Usage: $(SHELL) nvcc-libtool.sh <nvcc> [args...]

set -e

if [ $# -lt 1 ]; then
  echo "usage: $0 <nvcc> [args...]" >&2
  exit 2
fi

nvcc=$1
shift

# the argument of an nvcc option is passed on unchanged
prev=""
n=$#
while [ "$n" -gt 0 ]; do
  arg=$1
  shift

  case "$prev" in
    --compiler-options|-Xcompiler|--compiler-bindir|-ccbin|-Xlinker|--linker-options|-gencode|-arch|-code|-o|-I|-D|-L|-l)
      set -- "$@" "$arg"
      prev=$arg
      n=$((n - 1))
      continue
      ;;
  esac

  case "$arg" in
    -fPIC|-fpic|-fPIE|-fpie|-shared|-fno-*|-fstack-protector*|-ffunction-sections|-fdata-sections|-pthread|-flto|-flto=*|-ffat-lto-objects)
      set -- "$@" -Xcompiler "$arg"
      ;;
    *)
      set -- "$@" "$arg"
      ;;
  esac

  prev=$arg
  n=$((n - 1))
done

exec "$nvcc" "$@"

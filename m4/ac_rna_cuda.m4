#
# CUDA backend for MFE prediction
#
# Without --enable-cuda or --disable-cuda the backend is built if a usable CUDA
# toolkit is found. With --enable-cuda a missing or unusable toolkit is an error.
#
# Sets NVCC_BIN, NVCC_HOST_CC, NVCC_FLAGS, CUDA_LIBS, the config.h macro
# VRNA_WITH_CUDA and the automake conditional VRNA_AM_SWITCH_CUDA
#

AC_DEFUN([RNA_ENABLE_CUDA], [

  ## remember an explicit --enable-cuda before the feature default is applied
  cuda_user_choice="$enable_cuda"

  RNA_ADD_FEATURE([cuda],
                  [CUDA backend for batched MFE prediction (default: enabled if a CUDA toolkit is found)],
                  [yes])

  AC_ARG_VAR([NVCC_HOST_CC], [host compiler for nvcc @<:@default: $CC, or an older gcc that nvcc accepts@:>@])
  AC_ARG_VAR([CUDA_HOME], [CUDA toolkit installation prefix, as --with-cuda-prefix])
  AC_ARG_VAR([CUDA_PATH], [CUDA toolkit installation prefix, as --with-cuda-prefix])

  AC_ARG_WITH([cuda-prefix],
              [AS_HELP_STRING([--with-cuda-prefix=DIR],
                              [CUDA toolkit installation prefix @<:@default: autodetected@:>@])],
              [cuda_prefix="$withval"],
              [cuda_prefix=""])

  AC_ARG_WITH([cuda-arch],
              [AS_HELP_STRING([--with-cuda-arch=LIST],
                              [CUDA compute capabilities, comma separated, or `native' @<:@default: autodetected@:>@])],
              [cuda_arch="$withval"],
              [cuda_arch=""])

  cuda_report_nvcc=""
  cuda_report_arch=""
  cuda_report_host=""
  cuda_report_why=""
  cuda_report_hint=""

  RNA_FEATURE_IF_ENABLED([cuda],[

    ## find nvcc: --with-cuda-prefix, PATH, then the usual installation prefixes
    cuda_search_path=""
    AS_IF([test "x$cuda_prefix" != "x"],
          [cuda_search_path="$cuda_prefix/bin$PATH_SEPARATOR"])

    cuda_search_path="$cuda_search_path$PATH"

    for cuda_hint in "$CUDA_HOME" "$CUDA_PATH" "$CUDAToolkit_ROOT" "$CONDA_PREFIX" \
                     /usr/local/cuda /opt/cuda /usr/lib/cuda; do
      AS_IF([test "x$cuda_hint" != "x" && test -x "$cuda_hint/bin/nvcc"],
            [cuda_search_path="$cuda_search_path$PATH_SEPARATOR$cuda_hint/bin"])
    done

    ## side-by-side installations, newest first
    cuda_versioned=`ls -d /usr/local/cuda-* /opt/cuda-* 2>/dev/null | sort -Vr 2>/dev/null || ls -d /usr/local/cuda-* /opt/cuda-* 2>/dev/null | sort -r`
    for cuda_hint in $cuda_versioned; do
      AS_IF([test -x "$cuda_hint/bin/nvcc"],
            [cuda_search_path="$cuda_search_path$PATH_SEPARATOR$cuda_hint/bin"])
    done

    AC_PATH_PROG([NVCC_BIN], [nvcc], [no], [$cuda_search_path])

    AS_IF([test "x$NVCC_BIN" = "xno"],[
      cuda_report_why="no nvcc found on PATH, in CUDA_HOME/CUDA_PATH, or under /usr/local/cuda*"
      AS_IF([nvidia-smi -L >/dev/null 2>&1 || test -e /proc/driver/nvidia/version],[
        AS_IF([test -e /dev/dxg || test -d /usr/lib/wsl/lib],[
          cuda_report_hint="an NVIDIA GPU is visible (WSL) but no CUDA toolkit is installed: install the toolkit only, not a Linux driver, and re-run ./configure"
        ],[
          cuda_report_hint="an NVIDIA GPU is visible but no CUDA toolkit is installed: install one and re-run ./configure"
        ])
      ])
      enable_cuda=no
    ],[
      cuda_bindir=`AS_DIRNAME(["$NVCC_BIN"])`
      cuda_root=`AS_DIRNAME(["$cuda_bindir"])`
      AS_IF([test "x$cuda_prefix" != "x"], [cuda_root="$cuda_prefix"])

      cuda_version=`$NVCC_BIN --version 2>/dev/null | sed -n 's/.*release \([[0-9.]]*\).*/\1/p'`
      cuda_report_nvcc="$NVCC_BIN${cuda_version:+ (release $cuda_version)}"

      ## compute capabilities: as requested, else those of the local devices,
      ## else all that this toolkit supports
      cuda_arch_native=no
      AS_IF([test "x$cuda_arch" = "xnative"],
            [cuda_arch_native=yes; cuda_arch=""])

      AS_IF([test "x$cuda_arch" != "x"],[
        cuda_arch_list=`echo "$cuda_arch" | tr ',' ' '`
        cuda_arch_source="requested"
      ],[
        cuda_arch_supported=`$NVCC_BIN --list-gpu-code 2>/dev/null | sed -e 's/^sm_//' | tr '\n' ' '`

        AS_IF([test "x$cuda_arch_supported" = "x"],[
          ## nvcc without --list-gpu-code: try each capability
          echo '__global__ void k(void){}' > conftest_arch.cu
          cuda_arch_supported=""
          for a in 50 52 53 60 61 62 70 72 75 80 86 87 89 90 100 120; do
            AS_IF([$NVCC_BIN -gencode arch=compute_${a},code=sm_${a} -c conftest_arch.cu -o conftest_arch.cu.o >/dev/null 2>&1],
                  [cuda_arch_supported="$cuda_arch_supported $a"])
          done
          rm -f conftest_arch.cu conftest_arch.cu.o
        ])

        ## capabilities of the local devices
        cuda_local_cc=""
        for cuda_smi in "$cuda_root/bin/nvidia-smi" nvidia-smi; do
          AS_IF([test "x$cuda_local_cc" = "x"],[
            cuda_local_cc=`$cuda_smi --query-gpu=compute_cap --format=csv,noheader 2>/dev/null | tr -d ' .' | sort -u | tr '\n' ' '`
          ])
        done

        cuda_arch_list=""
        AS_IF([test "x$cuda_local_cc" != "x"],[
          for a in $cuda_local_cc; do
            for s in $cuda_arch_supported; do
              AS_IF([test "x$a" = "x$s"], [cuda_arch_list="$cuda_arch_list $a"])
            done
          done
          cuda_arch_source="detected from the local device(s)"
        ])

        AS_IF([test "x$cuda_arch_list" = "x"],[
          for a in 60 70 75 80 86 89 90 100 120; do
            for s in $cuda_arch_supported; do
              AS_IF([test "x$a" = "x$s"], [cuda_arch_list="$cuda_arch_list $a"])
            done
          done
          AS_IF([test "x$cuda_local_cc" = "x"],
                [cuda_arch_source="no local device, so a portable fat binary"],
                [cuda_arch_source="local device(s) $cuda_local_cc unsupported by this toolkit, so a portable fat binary"])
        ])
      ])

      AS_IF([test "x$cuda_arch_native" = "xyes"],[
        NVCC_ARCH_FLAGS="-arch=native"
        cuda_report_arch="native"
      ],[
        AS_IF([test "x$cuda_arch_list" = "x"],[
          cuda_report_why="$NVCC_BIN reports no usable compute capabilities"
          enable_cuda=no
        ],[
          NVCC_ARCH_FLAGS=""
          cuda_arch_highest=""
          for a in $cuda_arch_list; do
            NVCC_ARCH_FLAGS="$NVCC_ARCH_FLAGS -gencode arch=compute_${a},code=sm_${a}"
            cuda_arch_highest="$a"
          done
          ## PTX for the highest capability, for devices newer than any listed
          NVCC_ARCH_FLAGS="$NVCC_ARCH_FLAGS -gencode arch=compute_${cuda_arch_highest},code=compute_${cuda_arch_highest}"
          cuda_report_arch=`echo $cuda_arch_list | tr ' ' ','`" +PTX ($cuda_arch_source)"
        ])
      ])
    ])
  ])

  ## compile and link a CUDA program
  RNA_FEATURE_IF_ENABLED([cuda],[

    cat > conftest.cu <<_ACEOF
#include <cuda_runtime.h>
__global__ void vrna_conftest_kernel(int *p) { *p = 1; }
int main(void) { int n = 0; (void)cudaGetDeviceCount(&n); return 0; }
_ACEOF

    ## nvcc refuses host compilers newer than it knows: try $CC, then older ones
    ## the first word of $CC, which may carry options
    set dummy $CC
    cuda_cc_word=$[]2

    AS_IF([test "x$NVCC_HOST_CC" != "x"],
          [cuda_host_candidates="$NVCC_HOST_CC"],
          [cuda_host_candidates="$cuda_cc_word gcc-14 gcc-13 gcc-12 gcc-11 gcc-10 gcc-9 clang"])

    AC_MSG_CHECKING([whether $NVCC_BIN can compile a CUDA translation unit])

    cuda_host_ok=""
    for cuda_cc in $cuda_host_candidates; do
      AS_IF([test "x$cuda_host_ok" = "x"],[
        AS_IF([test "x$cuda_cc" = "x$cuda_cc_word"], [], [
          AS_IF([($cuda_cc --version) >/dev/null 2>&1], [], [continue])
        ])
        AS_IF([$NVCC_BIN -ccbin "$cuda_cc" $NVCC_ARCH_FLAGS -c conftest.cu -o conftest.cu.o >&AS_MESSAGE_LOG_FD 2>&1],
              [cuda_host_ok="$cuda_cc"])
      ])
    done

    AS_IF([test "x$cuda_host_ok" = "x"],[
      AC_MSG_RESULT([no])
      cuda_report_why="found $NVCC_BIN but it could not compile a trivial CUDA program with any available host compiler (see config.log)"
      enable_cuda=no
    ],[
      AC_MSG_RESULT([yes])
      NVCC_HOST_CC="$cuda_host_ok"
      cuda_report_host="$NVCC_HOST_CC"
      AS_IF([test "x$NVCC_HOST_CC" = "x$cuda_cc_word"], [],
            [cuda_report_host="$NVCC_HOST_CC (nvcc rejected $cuda_cc_word)"
             AC_RNA_ADD_WARNING([The CUDA objects will be built with $NVCC_HOST_CC rather than $cuda_cc_word, because nvcc
refused $cuda_cc_word. This normally works, since the interface between them is plain C,
but if the final link fails try --disable-cuda or a matching host compiler.])])

      ## libtool adds the PIC flags, see src/cuda/nvcc-libtool.sh
      NVCC_FLAGS="-O3 -DNDEBUG $NVCC_ARCH_FLAGS"

      cuda_libdir=""
      for d in "$cuda_root/lib64" "$cuda_root/lib" \
               "$cuda_root/lib64/stubs" "$cuda_root/targets/x86_64-linux/lib"; do
        AS_IF([test -f "$d/libcudart.so" || test -f "$d/libcudart.a"],
              [cuda_libdir="$d"; break])
      done

      ## the objects are C++; the runtime is linked statically where available
      AS_IF([test "x$cuda_libdir" != "x" && test -f "$cuda_libdir/libcudart_static.a"],
            [CUDA_LIBS="-L$cuda_libdir -lcudart_static -ldl -lrt -lpthread -lstdc++"],
            [test "x$cuda_libdir" != "x"],
            [CUDA_LIBS="-L$cuda_libdir -lcudart -lstdc++"],
            [CUDA_LIBS="-lcudart -lstdc++"])

      AS_IF([test -d "$cuda_root/include"],
            [NVCC_FLAGS="$NVCC_FLAGS -I$cuda_root/include"])

      ## RNAfold is linked by $CC, so the test links with it too
      AC_MSG_CHECKING([whether $CC links a CUDA program with $CUDA_LIBS])
      AS_IF([$CC $CFLAGS $LDFLAGS conftest.cu.o -o conftest.cu.exe $CUDA_LIBS $LIBS >&AS_MESSAGE_LOG_FD 2>&1],
            [AC_MSG_RESULT([yes])
             AC_DEFINE([VRNA_WITH_CUDA], [1],
                       [Build the CUDA backend for MFE prediction])],
            [AC_MSG_RESULT([no])
             cuda_report_why="compiled a CUDA program but $CC could not link it with $CUDA_LIBS (see config.log)"
             enable_cuda=no])

      rm -f conftest.cu.exe
    ])

    rm -f conftest.cu conftest.cu.o
  ])

  AS_IF([test "x$enable_cuda" = "xno" && test "x$cuda_user_choice" = "xyes"],[
    AC_MSG_FAILURE([
==========================
--enable-cuda was requested but the CUDA backend cannot be built:

  $cuda_report_why

Fix the toolkit, point at it with --with-cuda-prefix=DIR, or drop --enable-cuda
to let configure decide (it will then build RNAfold without the CUDA backend).
==========================
    ])
  ])

  AS_IF([test "x$enable_cuda" = "xno" && test "x$cuda_report_why" != "x"],
        [AC_MSG_NOTICE([CUDA backend not built: $cuda_report_why${cuda_report_hint:+; $cuda_report_hint}])])

  ## suffix of the CUDA backend line in the summary
  cuda_failed=""
  AS_IF([test "x$enable_cuda" = "xyes"],
        [cuda_failed="($cuda_report_nvcc, host compiler $cuda_report_host, $cuda_report_arch)"],
        [test "x$cuda_report_why" != "x"],
        [cuda_failed="($cuda_report_why)"])

  AC_SUBST(NVCC_BIN)
  AC_SUBST(NVCC_HOST_CC)
  AC_SUBST(NVCC_FLAGS)
  AC_SUBST(CUDA_LIBS)

  AM_CONDITIONAL(VRNA_AM_SWITCH_CUDA, test "x$enable_cuda" = "xyes")
])

dnl Retained for downstream Autotools projects; CMake is the recommended standalone build.
AC_INIT([curupixa],[0.6.0],[leomrtns@gmail.com],[],[https://github.com/leomrtns/curupixa])
AC_CONFIG_AUX_DIR([.])
AC_CONFIG_MACRO_DIR([m4])
AC_CONFIG_HEADERS([src/global/config.h])
AM_INIT_AUTOMAKE([-Wall foreign subdir-objects])
AC_USE_SYSTEM_EXTENSIONS
AM_MAINTAINER_MODE
m4_ifdef([AM_PROG_AR], [AM_PROG_AR])
AC_LANG([C])
AC_PROG_CC
AM_PROG_CC_C_O
AC_PROG_INSTALL
LT_INIT

AC_CHECK_HEADERS([unistd.h sys/time.h sys/times.h sys/syscall.h threads.h])
AC_SEARCH_LIBS([clock_gettime], [rt])
dnl Use the real prototype: AC_SEARCH_LIBS' char sqrt() conflicts with compiler
dnl builtins under caller-supplied -Werror and can silently omit the maths library.
AC_MSG_CHECKING([whether mathematical functions need libm])
AC_LINK_IFELSE([AC_LANG_PROGRAM([[#include <math.h>]], [[
  volatile double argument = 2.0;
  double (*volatile function)(double) = sqrt;
  return function(argument) < 0;
]])], [AC_MSG_RESULT([no])], [
  LIBS="-lm $LIBS"
  AC_LINK_IFELSE([AC_LANG_PROGRAM([[#include <math.h>]], [[
    volatile double argument = 2.0;
    double (*volatile function)(double) = sqrt;
    return function(argument) < 0;
  ]])], [AC_MSG_RESULT([yes])], [AC_MSG_ERROR([working mathematical functions are required])])
])
AC_SEARCH_LIBS([pthread_create], [pthread])

dnl A parent package controls optimisation, architecture and instrumentation flags.
AX_APPEND_COMPILE_FLAGS([-std=c17], [AM_CFLAGS])
AC_ARG_ENABLE([openmp], AS_HELP_STRING([--enable-openmp], [enable optional OpenMP compilation]), [],
  [enable_openmp=no])
AS_IF([test "x$enable_openmp" = xyes], [
  AC_OPENMP
  AS_IF([test "x$ac_cv_prog_c_openmp" = xunsupported], [AC_MSG_ERROR([OpenMP requested but unavailable])])
  AC_DEFINE([CRPX_ENABLE_OPENMP], [1], [Enable user-requested parallel batches])
])
AC_SUBST([OPENMP_CFLAGS])

AC_ARG_ENABLE([sse], AS_HELP_STRING([--enable-sse], [require SSE4.2 on the target CPU]), [], [enable_sse=no])
AS_IF([test "x$enable_sse" = xyes], [
  AC_DEFINE([HAVE_SSE], [1], [Define if SSE4.2 instructions are requested])
  AX_APPEND_COMPILE_FLAGS([-msse4.2], [AM_CFLAGS])
])
AC_ARG_ENABLE([avx2], AS_HELP_STRING([--enable-avx2], [require AVX2 and FMA on the target CPU]), [],
  [enable_avx2=no])
AS_IF([test "x$enable_avx2" = xyes], [
  AC_DEFINE([HAVE_AVX], [1], [Define if AVX2 and FMA instructions are requested])
  AX_APPEND_COMPILE_FLAGS([-mavx2 -mfma], [AM_CFLAGS])
])
AC_ARG_ENABLE([rdrnd], AS_HELP_STRING([--enable-rdrnd], [require RDRAND on the target CPU]), [],
  [enable_rdrnd=no])
AS_IF([test "x$enable_rdrnd" = xyes], [
  AC_DEFINE([HAVE_RDRND], [1], [Define if RDRAND instructions are requested])
  AX_APPEND_COMPILE_FLAGS([-mrdrnd], [AM_CFLAGS])
])
AC_ARG_ENABLE([debug], AS_HELP_STRING([--enable-debug], [enable compiler diagnostics]), [], [enable_debug=no])
AS_IF([test "x$enable_debug" = xyes], [
  AC_DEFINE([CURUPIXA_DEBUG], [1], [Enable debugging diagnostics])
  AX_APPEND_COMPILE_FLAGS([-g -Wall -Wextra], [AM_CFLAGS])
])

AC_ARG_ENABLE([zlib], AS_HELP_STRING([--enable-zlib], [enable gzip file streams]), [], [enable_zlib=no])
AS_IF([test "x$enable_zlib" = xyes], [
  AC_CHECK_HEADER([zlib.h], [], [AC_MSG_ERROR([zlib headers are required for --enable-zlib])])
  AC_CHECK_LIB([z], [gzopen], [], [AC_MSG_ERROR([zlib is required for --enable-zlib])])
  AC_DEFINE([HAVE_ZLIB], [1], [Enable gzip file streams])
])
AC_ARG_ENABLE([bzip2], AS_HELP_STRING([--enable-bzip2], [enable bzip2 file streams]), [], [enable_bzip2=no])
AS_IF([test "x$enable_bzip2" = xyes], [
  AC_CHECK_HEADER([bzlib.h], [], [AC_MSG_ERROR([bzip2 headers are required for --enable-bzip2])])
  AC_CHECK_LIB([bz2], [BZ2_bzopen], [], [AC_MSG_ERROR([bzip2 is required for --enable-bzip2])])
  AC_DEFINE([HAVE_BZIP2], [1], [Enable bzip2 file streams])
])
AC_ARG_ENABLE([zstd], AS_HELP_STRING([--enable-zstd], [enable Zstandard streams]), [], [enable_zstd=no])
AS_IF([test "x$enable_zstd" = xyes], [
  AC_CHECK_HEADER([zstd.h], [], [AC_MSG_ERROR([zstd.h required])])
  AC_CHECK_LIB([zstd], [ZSTD_compressStream2], [], [AC_MSG_ERROR([libzstd >= 1.4 required])])
  AC_DEFINE([HAVE_ZSTD], [1], [Enable Zstandard streams])
])
AC_ARG_ENABLE([lzma], AS_HELP_STRING([--enable-lzma], [enable XZ file streams]), [], [enable_lzma=no])
AS_IF([test "x$enable_lzma" = xyes], [
  AC_CHECK_HEADER([lzma.h], [], [AC_MSG_ERROR([liblzma headers are required for --enable-lzma])])
  AC_CHECK_LIB([lzma], [lzma_stream_decoder], [], [AC_MSG_ERROR([liblzma is required for --enable-lzma])])
  AC_DEFINE([HAVE_LZMA], [1], [Enable XZ file streams])
  AC_CHECK_FUNCS([lzma_stream_encoder_mt lzma_stream_encoder_mt_memusage lzma_stream_decoder_mt])
])

CURUPIXA_PC_LIBS_PRIVATE="$LIBS $OPENMP_CFLAGS"
CURUPIXA_PC_CFLAGS=""
AC_SUBST([CURUPIXA_PC_LIBS_PRIVATE])
AC_SUBST([CURUPIXA_PC_CFLAGS])
AC_ARG_ENABLE([phylogenetics], AS_HELP_STRING([--disable-phylogenetics], [build portable general-purpose Core only]), [],
  [enable_phylogenetics=yes])
AM_CONDITIONAL([BUILD_PHYLOGENETICS], [test "x$enable_phylogenetics" = xyes])
AC_ARG_ENABLE([gene-species], AS_HELP_STRING([--disable-gene-species], [build general phylogenetics only]), [],
  [enable_gene_species=$enable_phylogenetics])
AC_ARG_ENABLE([inference], AS_HELP_STRING([--disable-inference], [omit inference algorithms]), [],
  [enable_inference=$enable_gene_species])
AS_IF([test "x$enable_inference" = xyes && test "x$enable_gene_species" != xyes],
  [AC_MSG_ERROR([inference requires gene-species])])
AM_CONDITIONAL([BUILD_GENE_SPECIES], [test "x$enable_gene_species" = xyes])
AM_CONDITIONAL([BUILD_INFERENCE], [test "x$enable_inference" = xyes])
AS_IF([test "x$enable_gene_species" = xyes && test "x$enable_phylogenetics" != xyes],
  [AC_MSG_ERROR([gene-species requires phylogenetics])])
CURUPIXA_PC_TOP=curupixa-core
AS_IF([test "x$enable_phylogenetics" = xyes], [CURUPIXA_PC_TOP=curupixa-phylogenetics])
AS_IF([test "x$enable_gene_species" = xyes], [CURUPIXA_PC_TOP=curupixa-gene-species])
AS_IF([test "x$enable_inference" = xyes], [CURUPIXA_PC_TOP=curupixa-inference])
AC_SUBST([CURUPIXA_PC_TOP])
CURUPIXA_UMBRELLA_INCLUDES='#include "core.h"'
AS_IF([test "x$enable_phylogenetics" = xyes], [CURUPIXA_UMBRELLA_INCLUDES='#include "phylogenetics.h"'])
AS_IF([test "x$enable_gene_species" = xyes], [CURUPIXA_UMBRELLA_INCLUDES='#include "gene_species.h"'])
AS_IF([test "x$enable_inference" = xyes], [CURUPIXA_UMBRELLA_INCLUDES='#include "inference.h"'])
AC_SUBST([CURUPIXA_UMBRELLA_INCLUDES])
AC_SUBST([AM_CFLAGS])
AC_CONFIG_FILES([src/curupixa.h:cmake/umbrella.h.in Makefile src/Makefile src/global/Makefile tests/Makefile curupixa.pc
  curupixa-core.pc curupixa-runtime.pc curupixa-phylogenetics.pc curupixa-gene-species.pc curupixa-inference.pc])
AC_OUTPUT

AM_CPPFLAGS = -I$(top_builddir)/src/global -I$(top_srcdir)/include/curupixa -I$(top_srcdir)/include/curupixa/global
AM_CFLAGS = @AM_CFLAGS@ @OPENMP_CFLAGS@
common_headers = $(top_srcdir)/include/curupixa/global/context_types.h $(top_srcdir)/include/curupixa/global/global_variable.h $(top_srcdir)/include/curupixa/global/lowlevel.h $(top_srcdir)/include/curupixa/global/maths_and_bits.h \
  $(top_srcdir)/include/curupixa/global/hash_functions_generators.h $(top_srcdir)/include/curupixa/global/hash_functions.h $(top_srcdir)/include/curupixa/global/random_number.h $(top_srcdir)/include/curupixa/global/random_number_generators.h
common_src = global_variable.c lowlevel.c maths_and_bits.c internal_random_constants.c \
  hash_bytes.c hash_metro.c hash_functions_generators.c hash_functions.c random_number.c random_number_generators.c

otherincludedir = $(includedir)/curupixa/global
otherinclude_HEADERS = config.h $(common_headers)
noinst_LTLIBRARIES = libcrpxglobal.la
libcrpxglobal_la_SOURCES = $(common_src) $(common_headers)
noinst_HEADERS = hash_bytes_internal.h runtime_internal.h internal_random_constants.h

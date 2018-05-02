dnl Process this file with autoconf to produce a configure script.
AC_INIT(DRIMM,2.3)
AC_CONFIG_SRCDIR(src/drimm.cc)
AM_INIT_AUTOMAKE
AM_CONFIG_HEADER(config.h)

dnl Checks for programs.
AC_CONFIG_MACRO_DIR([m4])
AC_PROG_AWK
AC_PROG_CC
AC_PROG_CXX
AC_PROG_INSTALL
AC_PROG_LN_S
LT_INIT
AC_PROG_F77
AC_F77_LIBRARY_LDFLAGS
AC_PROG_LIBTOOL

CXXFLAGS="-O2"
AC_ARG_ENABLE(debug, [ --enable-debug    Debug Mode],
CXXFLAGS="-g" )

dnl Checks for libraries.
AC_CHECK_LIB(m,main)
AC_CHECK_LIB(c,main)
AC_PATH_PROG(GSLCONFIG,gsl-config)
if test "x${GSLCONFIG}" == "x" ; then
  AC_MSG_ERROR("GSL library! DRIMM cannot be compiled.")
fi
AC_LANG_CPLUSPLUS
AC_LANG_C

dnl Checks for header files.
AC_HEADER_STDC

dnl Checks for typedefs, structures, and compiler characteristics.
AC_C_CONST
AC_C_INLINE

dnl Checks for library functions.

AC_PROG_MAKE_SET

AC_OUTPUT(Makefile src/Makefile src/blas/Makefile src/lapack/Makefile src/argtable2/Makefile src/seqpp/Makefile)

AUTOMAKE_OPTIONS = gnu
SUBDIRS = src
ACLOCAL_AMFLAGS = -I m4

# Tests ("make check"): see tests/*.sh
TESTS = tests/lambda.sh tests/pvalue.sh tests/reliability.sh tests/probalength.sh \
  tests/config.sh tests/probaword.sh tests/help.sh tests/modelsize.sh tests/order2.sh \
  tests/samplepaths.sh
AM_TESTS_ENVIRONMENT = DRIMM_BIN='$(abs_top_builddir)/src'; DRIMM_DATA='$(abs_top_srcdir)/src'; \
  DRIMM_VERSION='$(PACKAGE_VERSION)'; export DRIMM_BIN DRIMM_DATA DRIMM_VERSION;
EXTRA_DIST = tests/common.sh $(TESTS)

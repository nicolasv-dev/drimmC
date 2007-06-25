bin_PROGRAMS = DRIMM PVALUE PROBA PROBAvh PVALUEvh 

DRIMM_SOURCES = drimm.cc Drifting_Markov.cc Drifting_Markov.h Polynomial.cc Polynomial.h Splines.cc Splines.h Splines_H.cc Splines_H.h Splines_M.cc Splines_M.h Tools.cc Tools.h Word.cc Word.h

PVALUE_SOURCES = pvalue.cc Drifting_Markov.cc Drifting_Markov.h Polynomial.cc Polynomial.h Splines.cc Splines.h Splines_H.cc Splines_H.h Splines_M.cc Splines_M.h Tools.cc Tools.h Word.cc Word.h

PROBA_SOURCES = proba.cc Drifting_Markov.cc Drifting_Markov.h Polynomial.cc Polynomial.h Splines.cc Splines.h Splines_H.cc Splines_H.h Splines_M.cc Splines_M.h Tools.cc Tools.h Word.cc Word.h

PROBAvh_SOURCES = proba_van_helden.cc Drifting_Markov.cc Drifting_Markov.h Polynomial.cc Polynomial.h Splines.cc Splines.h Splines_H.cc Splines_H.h Splines_M.cc Splines_M.h Tools.cc Tools.h Word.cc Word.h

PVALUEvh_SOURCES = pvalue_van_helden.cc Drifting_Markov.cc Drifting_Markov.h Polynomial.cc Polynomial.h Splines.cc Splines.h Splines_H.cc Splines_H.h Splines_M.cc Splines_M.h Tools.cc Tools.h Word.cc Word.h

SUBDIRS = lapack blas
LDADD = -lseqpp lapack/libLapack.a blas/libBlas.a @FLIBS@
INCLUDES = -I/usr/local/seqpp/include
EXTRA_DIST = dna.alpha lambda.fa 
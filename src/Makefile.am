bin_PROGRAMS = DRIMM PVALUEdmm PROBAword PROBAlength #DISTdmm PVALUEhmm ZSCOREdmm

DRIMM_SOURCES = drimm.cc Drifting_Markov.cc Drifting_Markov.h Polynomial.cc Polynomial.h Polynomial_M.cc Polynomial_M.h Softmax_M.cc Softmax_M.h Splines.cc Splines.h Splines_H.cc Splines_H.h Splines_M.cc Splines_M.h Tools.cc Tools.h Word.cc Word.h

PVALUEdmm_SOURCES = pvalue_dmm.cc Drifting_Markov.cc Drifting_Markov.h Polynomial.cc Polynomial.h Polynomial_M.cc Polynomial_M.h Softmax_M.cc Softmax_M.h Splines.cc Splines.h Splines_H.cc Splines_H.h Splines_M.cc Splines_M.h Tools.cc Tools.h Word.cc Word.h automate.cc automate.h

PROBAword_SOURCES = proba_word.cc Drifting_Markov.cc Drifting_Markov.h Polynomial.cc Polynomial.h Polynomial_M.cc Polynomial_M.h Softmax_M.cc Softmax_M.h Splines.cc Splines.h Splines_H.cc Splines_H.h Splines_M.cc Splines_M.h Tools.cc Tools.h Word.cc Word.h

PROBAlength_SOURCES = proba_length.cc Drifting_Markov.cc Drifting_Markov.h Polynomial.cc Polynomial.h Polynomial_M.cc Polynomial_M.h Softmax_M.cc Softmax_M.h Splines.cc Splines.h Splines_H.cc Splines_H.h Splines_M.cc Splines_M.h Tools.cc Tools.h Word.cc Word.h

#PVALUEhmm_SOURCES = pvalue_hmm.cc Drifting_Markov.cc Drifting_Markov.h Polynomial.cc Polynomial.h Polynomial_M.cc Polynomial_M.h Softmax_M.cc Softmax_M.h Splines.cc Splines.h Splines_H.cc Splines_H.h Splines_M.cc Splines_M.h Tools.cc Tools.h Word.cc Word.h HMMSegmentation.cc HMMSegmentation.h

#DISTdmm_SOURCES = distance.cc Drifting_Markov.cc Drifting_Markov.h Polynomial.cc Polynomial.h Polynomial_M.cc Polynomial_M.h Softmax_M.cc Softmax_M.h Splines.cc Splines.h Splines_H.cc Splines_H.h Splines_M.cc Splines_M.h Tools.cc Tools.h Word.cc Word.h

#ZSCOREdmm_SOURCES = zscore.cc Drifting_Markov.cc Drifting_Markov.h Polynomial.cc Polynomial.h Polynomial_M.cc Polynomial_M.h Softmax_M.cc Softmax_M.h Splines.cc Splines.h Splines_H.cc Splines_H.h Splines_M.cc Splines_M.h Tools.cc Tools.h Word.cc Word.h


SUBDIRS = lapack blas seqpp argtable2
AM_LDFLAGS = `@GSLCONFIG@ --libs` argtable2/libargtable2.la seqpp/libseqpp.a lapack/libLapack.a blas/libBlas.a @FLIBS@ -lgsl -lgslcblas
AM_CXXFLAGS =  `@GSLCONFIG@ --cflags` `@GSLCONFIG@ --libs` -fpic -Wall -Wextra 
AM_CPPFLAGS = -I@top_srcdir@/ -I.. -fpic -Wall -Wextra 
EXTRA_DIST = dna.alpha lambda.fa 

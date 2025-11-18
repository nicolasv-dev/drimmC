noinst_LIBRARIES = libseqpp.a 
libseqpp_a_SOURCES =   Markov.cc Markov.h  Sequence.h Sequence.cc SequenceSet.h SequenceSet.cc Translator.cc Translator.h  arnoldi.cc arnoldi.h  const.h  fhqr2.f fcdiv.f Coder.cc Coder.h # PrimaryCount.cc PrimaryCount.h PrimarySequence.cc PrimarySequence.h PrimarySequenceSet.h Sequence.cc Sequence.h SequenceSet.cc SequenceSet.h
#libseqpp_a_SOURCES = Coder.cc Coder.h  Markov.cc Markov.h PrimaryCount.cc PrimaryCount.h PrimarySequence.cc PrimarySequence.h PrimarySequenceSet.h Sequence.cc Sequence.h SequenceSet.cc SequenceSet.h Translator.cc Translator.h  arnoldi.cc arnoldi.h  const.h  fhqr2.f fcdiv.f
AM_LDFLAGS =  `@GSLCONFIG@ --libs` 
AM_CXXFLAGS = -I.. `@GSLCONFIG@ --cflags` `@GSLCONFIG@ --libs`
AM_CPPFLAGS = -I@top_srcdir@/seqpp/  -I.. -fpic -Wall -Wextra 

---
title: 'DRIMM: A C++ software for drifting Markov models'
tags:
  - C++
  - statistics
  - Markov chains
  - non-homogeneous Markov chains
  - DNA sequences
  - word statistics
  - reliability
authors:
  - name: Nicolas Vergne
    orcid: 0000-0001-5757-074X
    affiliation: 1
affiliations:
 - name: Laboratory of Mathematics Raphaël Salem (LMRS), UMR CNRS 6085, University of Rouen Normandy, France
   index: 1
date: 29 November 2026
year: 2026
citation_author: Vergne
journal: JOSS
bibliography: paper.bib
output: rticles::joss_article
---

# Summary

Biological sequences such as genomes are heterogeneous: the frequencies of nucleotides and
of short words change along the sequence. Drifting Markov models (DMMs) describe this
heterogeneity with a Markov chain of order $k$ whose transition matrix varies smoothly with
the position. For a sequence $X_0, \ldots, X_n$, the transition matrix at position $t$ is
$\Pi_{t/n}$; in the simplest, linear case,

$$\Pi_{\frac{t}{n}} = \left(1 - \frac{t}{n}\right) \Pi_0 + \frac{t}{n} \Pi_1,$$

and more generally $\Pi_{t/n}$ is a polynomial or a spline function of $t/n$ defined by a few
Markov transition matrices [@Vergne:2008]. A DMM has far fewer parameters than a general
non-homogeneous Markov chain, while capturing a drift that a homogeneous chain cannot.

DRIMM (DRIfting Markov Models) is a command-line software, written in C++, that estimates
DMMs from one or several sequences and uses them: it computes the log-likelihood and the AIC
and BIC criteria, stationary laws and marginal distributions along the sequence, simulates
sequences, computes reliability measures, and evaluates the probabilities of words and the
exact p-values of their numbers of occurrences.

# Statement of need

DMMs were introduced to model DNA sequences [@Vergne:2008; @Vergne:thesis], where they
compare favorably with homogeneous Markov chains and hidden Markov models according to
information criteria. They are also used to analyze the reliability of multi-state systems
whose behavior drifts over time [@Barbu:2019]. Applying these models requires software that
estimates them efficiently on long sequences (bacterial genomes have millions of positions),
offers several kinds of drift, and computes the quantities needed in practice. In
particular, the exceptionality of a word (is a restriction site or a motif more or less
frequent than expected?) must be assessed under the drifting model itself, which requires
exact distributions of word counts in a non-homogeneous Markov chain.

DRIMM addresses these needs for researchers in bioinformatics, statistics and reliability.
It handles alphabets of any size (DNA, proteins), any order and degree, one or several
sequences (one model per sequence, the mean of the models, or a single model for all the
sequences), and writes each estimated model in a configuration file that the other programs
of the software read.

# State of the field

Homogeneous Markov chains and hidden Markov models of biological sequences are implemented,
for instance, in the C++ library seq++ [@seqpp:2005], and statistics of words in homogeneous
Markov chains in SPatt [@Nuel:2005; @Nuel:2006]; these tools do not handle a transition
matrix that drifts along the sequence. In R, the package drimmR [@drimmR] estimates
polynomial DMMs and computes their reliability measures and word probabilities, and the
packages smmR [@smmR:2023] and dsmmR [@dsmmR:2024] handle (drifting) semi-Markov models.
DRIMM is the reference implementation of DMMs: it offers models that are not available
elsewhere (polynomial drift on the logit scale, spline drifts), exact p-values of word
counts, and the speed of compiled code on long sequences. The web interface WebDRIMM
[@WebDRIMM:2018] runs DRIMM for users who do not use the command line.

# Software design

DRIMM is written in C++ around an abstract class `Drifting_Markov`, which gives the
transition matrix $\Pi_{t/n}$ at any position and implements all the quantities computed from
a model (likelihood, stationary laws, distributions, simulation, reliability measures). Each
kind of drift is a subclass, selected by an option:

| Option | Drift of $\Pi_{t/n}$ | Estimation |
|---|---|---|
| `-Poly`, `-PolyM` | polynomial of degree $d$ | least squares |
| `-Softmax` | polynomial of degree $d$ on the logit scale | maximum likelihood (Newton–Raphson) |
| `-SpM`, `-SpH`, `-Spl` | polynomial or cubic splines with $N$ segments | least squares |

The least squares estimators have closed forms or are obtained by block Gauss–Seidel
iterations; their negative estimates are set to 0 before the rows are normalized. The
softmax model keeps every transition matrix stochastic, so that high degrees can be used.

Four programs share these classes. `DRIMM` estimates a model, or reloads one from its
configuration file, and computes its characteristics, including the reliability,
availability, maintainability and BMP and RG failure rates [@Barbu:2019; @Roy:1992].
`PVALUEdmm` computes the exact p-value of the number of occurrences of a word: following
@Nuel:2006, the word is recognized by a deterministic finite automaton, and the distribution
of its count under the DMM is obtained by an exact backward recursion along the sequence,
whose cost is linear in the length of the sequence. `PROBAword` and `PROBAlength` give the
probabilities of words at each position. DRIMM relies on LAPACK and BLAS routines and on a
part of seq++, distributed with the source code, and on the GSL; it is built with the GNU
autotools (`./configure && make`).

The results of DRIMM agree with those of drimmR on the genome of the bacteriophage lambda
(estimated matrices, log-likelihood, AIC, BIC, reliability), the p-values of `PVALUEdmm`
with exact distributions obtained by enumerating all the sequences of small models, and the
softmax estimator with an independent maximum likelihood optimization. These comparisons
are part of the tests run by `make check` and by the continuous integration of the
repository.

# Example

The phage lambda genome (48,502 nucleotides) is provided with the software. The following
commands fit a linear DMM of order 1, then compute the p-value of the 5 occurrences of the
EcoRI restriction site `gaattc`:

```bash
DRIMM -Poly -deg 1 -order 1 -a dna.alpha -s lambda.fa -out lambda -L -AIC -BIC
PVALUEdmm -w gaattc -c 5 -a dna.alpha -cf lambda.config_0.out
```

The model is written in `lambda.config_0.out`, with its log-likelihood ($-66482.59$), AIC and
BIC. `PVALUEdmm` reports 16.13 expected occurrences of `gaattc` and
$\mathbb{P}(N \leq 5) = 0.0012$: the restriction site is strongly avoided in the genome, even
when the drift of its composition is taken into account.

# Research impact statement

DRIMM was developed with the theory of DMMs [@Vergne:2008; @Vergne:thesis], where it was used
to model DNA sequences, to segment the phage lambda genome, to detect origins of replication
in bacteria and to search for rare words. It has been distributed publicly since 2007, first
by the Statistics and Genome laboratory (Évry) and then by the University of Rouen Normandy,
with the web interface WebDRIMM [@WebDRIMM:2018]. The reliability measures of @Barbu:2019 are
implemented in DRIMM, and the R package drimmR [@drimmR] was validated against it. Version
2.7 adds the softmax drift, corrects the spline estimators and makes the p-values of word
counts exact for drifting models.

# AI usage disclosure

Generative AI was used for version 2.7 of DRIMM and for this paper. Claude (Anthropic, model
Claude Opus 5.5, used through Claude Code) helped to identify and correct bugs (spline
estimators, p-values of word counts, automaton recognizing the words), to implement the
softmax model, to write the documentation (README, NEWS and the notes in `doc/`), to build the
git history of the versions from the archives, and to draft this paper. Versions 1.1 to 2.5
were developed without generative AI. The author reviewed, modified and validated all
AI-generated content and made the design decisions; the changes were checked by comparisons
with exact computations, with independent implementations and with the R package drimmR.

# Acknowledgements

The author thanks Grégory Nuel for the automaton and the algorithms of SPatt on which
`PVALUEdmm` is based, the developers of seq++, Arnaud Lefebvre for his help with the
development of the previous versions of DRIMM, Geoffray Brelurut, who identified the
limitation of the former p-value algorithm for drifting models, and Vlad Stefan Barbu for the
reliability measures.

# References

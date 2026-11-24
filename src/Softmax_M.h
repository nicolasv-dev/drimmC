/* Softmax_M.h
 *
 * Copyright (C) 2026 Nicolas Vergne (class added in DRIMM 2.7)
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 2 of the License, or (at
 * your option) any later version.
 *
 * This program is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program; if not, write to the Free Software
 * Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.
 */

#ifndef SOFTMAX_M_H
#define SOFTMAX_M_H

#include <Drifting_Markov.h>

using namespace std;

//===========================================================================================
//===========================================================================================
//
// Softmax drifting Markov model (multinomial logistic drift)
//
//   Pi_{t/n}(u,v) = exp(eta_uv(t/n)) / sum_w exp(eta_uw(t/n))
//
//   eta_uv(x) = sum_{k=0}^{d} beta_k(u,v) L_k(x),   0 <= x = t/n <= 1
//
// u is a context (word of size _order), v a letter, d the degree.
// L_k is the shifted Legendre polynomial of degree k on [0,1]
// (L_0 = 1, L_1 = 2x-1, ...): same space of functions as x^k (method -PolyM) but
// the Newton systems stay well conditioned for high degrees (d = 8, ...).
// Identifiability: beta_k(u, last letter) = 0 (reference letter).
//
// Pi_{t/n} is always a stochastic matrix: no truncation of negative values and no
// renormalization, contrary to -Poly / -PolyM.
//
// Estimation: maximum likelihood, separately for each context u (the log-likelihood
// is a sum over the contexts). For each u, it is a multinomial logistic regression
// of the next letter on (L_0(t/n), ..., L_d(t/n)): the log-likelihood is concave and
// is maximized by Newton-Raphson (Cholesky solve with Lapack dposv) with step halving.
// A small ridge penalty (_ridge/2) * ||beta_u||^2 is added: it keeps the estimator
// finite when a transition u->v is never observed (otherwise beta -> -infinity) and
// gives the uniform law for a context never observed.
//
// Number of parameters: (d+1) * |E|^order * (|E|-1), as -PolyM.
//
//===========================================================================================
//===========================================================================================

class Softmax_M : public Drifting_Markov
{

private:

  int _degree;                     //Degree of the polynomial eta_uv
  int _nbM;                        //Number of coefficients by eta_uv (= degree + 1)
  int _K;                          //Number of parameters of the model (_K = _nbM * nbl * (nbc-1))
                                   //nbl = _alphabet_size^_order, nbc = _alphabet_size
  double *** _TM;                  //Coefficients: _TM[k][u][v] = beta_k(u,v), k=0.._nbM-1
                                   //(_TM[k][u][nbc-1] = 0, reference letter)
  double _ridge;                   //Ridge penalty of the maximum likelihood
  int _max_iter;                   //Maximum number of Newton iterations by context
  double _tol;                     //Convergence: max |Newton step| < _tol
  int _nb_not_converged;           //Number of contexts for which Newton did not converge

  double * _work_a;                //Work vector of size _nbM (Legendre polynomials)
  double * _work_p;                //Work vector of size nbc (one line of Pi_t)

  //Allocation of matrices table (coefficients beta)
  void alloc_TM(double *** TM);
  //Initialization of matrices table to zero
  void init_TM(double *** TM);
  //Shifted Legendre polynomials L_0(x),...,L_d(x) in a[0.._nbM-1]
  void legendre(double x, double * a);
  //Number of transitions observed for each context in seq (added to nv)
  void count_visits(const Sequence & seq, long * nv);
  //Positions (x = t/nd) and next letters of the transitions of each context (filled
  //from pos[u]; pos[u] is incremented)
  void init_visits(const Sequence & seq, long ns, double ** X, int ** V, long * pos);
  //Maximum likelihood of one context u (nv transitions) by Newton-Raphson.
  //beta[k][v] is the result (beta[k][nbc-1] = 0). Returns the number of iterations
  //(-1 if no convergence).
  int fit_context(long nv, const double * X, const int * V, double ** beta);
  //Maximum likelihood over the nbs sequences seqs[0..nbs-1] (sum of the
  //log-likelihoods); n[i] is the model size of seqs[i] (0 = sequence size - 1).
  //The coefficients are written in TM.
  void fit(int nbs, const Sequence ** seqs, const long * n, double *** TM);
  //Allocation of the work vectors
  void alloc_work();

public:

  //---------------//
  // Constructeurs //
  //---------------//

  //DMM from one sequence
  Softmax_M(const Sequence & seq, int degree, long  n = 0, double ridge = 1e-6);

  //DMM from a group of sequences (mean of the coefficients beta of each sequence)
  Softmax_M(const SequenceSet & seqset, int degree, long  * n = NULL, double ridge = 1e-6);

  //DMM from a group of sequences (sum of the log-likelihoods over the sequences)
  Softmax_M( int degree, const SequenceSet & seqset, long  * n = NULL, double ridge = 1e-6);

  //DMM from a config_file
  Softmax_M(char * config_file);

  //Copy constructor
  Softmax_M(Softmax_M & C);


  //-------------//
  // Destructeur //
  //-------------//

  virtual ~Softmax_M();

  //----------//
  // Methodes //
  //----------//

  //Number of parameters = k
  virtual int nb_param();

  //Pi_t(u,v) where code=code(uv)
  //Warning: Code of aaa = 0.
  //0 <= t <= _n-1
  virtual double Pi(int t, int code);

  //Pi_t(i,j)
  //0<=i<=nbl-1 and 0<=j<=nbc-1
  //0<=t<=_n-1
  virtual double Pi(int t, int i, int j);

  //Degree
  virtual int degree();

  //Edit a configuration file of the DMM (method = 5)
  virtual int config_file(ofstream& cf);

  //Number of contexts for which Newton-Raphson did not converge
  int nb_not_converged();
};

//===========================================================================================
//===========================================================================================

#endif //SOFTMAX_M_H

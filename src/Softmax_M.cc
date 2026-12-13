/* Softmax_M.cc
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

#include "Softmax_M.h"

//===================================================================================
//===================================================================================

//////////////////
// CONSTRUCTORS //
//////////////////

//###################################################################################

//Allocation of matrices table (coefficients beta)

void Softmax_M::alloc_TM(double *** TM)
{
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  int i,c;
  for(c=0;c<_nbM;c++)
    {
      TM[c] = new double * [nbl];
      TM[c][0]= new double [nbl*nbc];
      for(i=1;i<nbl;i++)
	{
	  TM[c][i] = TM[c][i-1]+ nbc;
	}
    }
}

//###################################################################################

//Initialization of matrices table to zero

void Softmax_M::init_TM(double *** TM)
{
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  int i,j,c;
  for(c=0; c<_nbM; c++)
    {
      for(i=0;i<nbl;i++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      TM[c][i][j] = 0;
	    }
	}
    }
}

//###################################################################################

//Allocation of the work vectors used by Pi and fit_context

void Softmax_M::alloc_work()
{
  _work_a = new double [_nbM];
  _work_p = new double [_alphabet_size];
}

//###################################################################################

//Shifted Legendre polynomials on [0,1]:
//  L_0(x) = 1, L_1(x) = 2x-1,
//  (k+1) L_{k+1}(x) = (2k+1) (2x-1) L_k(x) - k L_{k-1}(x)

void Softmax_M::legendre(double x, double * a)
{
  int k;
  double y=2*x-1;
  a[0]=1;
  if(_nbM>1)
    {
      a[1]=y;
    }
  for(k=1;k+1<_nbM;k++)
    {
      a[k+1]=(double(2*k+1)*y*a[k]-double(k)*a[k-1])/double(k+1);
    }
}

//###################################################################################

//Number of transitions of each context in seq (added to nv)
//Same loop as Polynomial_M::init_table.

void Softmax_M::count_visits(const Sequence & seq, long * nv)
{
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  long k;
  long size= seq.tell_length();
  int u,v;
  int i;

  //Code of words of size _order between ud and uf
  int ud=0;
  for(i=1;i<_order;i++)
    {
      ud+=int(pow(double(_alphabet_size),i));
    }

  for(k=_order;k<size;k++)
    {
      v=seq.tell_int(k);
      //Order 0 Markov model : only one context
      if(_order==0)
	{
	  u=0;
	}
      else
	{
	  u=int(seq.tell_code(k)/_alphabet_size-1)-ud;
	}
      //Invalid letters are ignored
      if((u>=0)&&(u<nbl)&&(v>=0)&&(v<nbc))
	{
	  nv[u]++;
	}
    }
}

//###################################################################################

//Positions x = k/nd and next letters of the transitions of each context.
//X[u][pos[u]] and V[u][pos[u]] are filled and pos[u] is incremented.
//nd = model size n = sequence size - 1 (also when the model size is given, DRIMM 2.8.1):
//same convention as Polynomial_M::init_table.

void Softmax_M::init_visits(const Sequence & seq, long ns, double ** X, int ** V, long * pos)
{
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  long k;
  long size= seq.tell_length();
  int u,v;
  int i;

  int ud=0;
  for(i=1;i<_order;i++)
    {
      ud+=int(pow(double(_alphabet_size),i));
    }

  //nd = model size n = sequence size - 1 (DRIMM 2.8.1: 2.8 used n - 1 when -n was given)
  double nd=double(ns);
  if(ns==0)
    {
      nd=double(size-1);
    }

  for(k=_order;k<size;k++)
    {
      v=seq.tell_int(k);
      if(_order==0)
	{
	  u=0;
	}
      else
	{
	  u=int(seq.tell_code(k)/_alphabet_size-1)-ud;
	}
      if((u>=0)&&(u<nbl)&&(v>=0)&&(v<nbc))
	{
	  X[u][pos[u]]=double(k)/nd;
	  V[u][pos[u]]=v;
	  pos[u]++;
	}
    }
}

//###################################################################################

//Maximum likelihood of one context by Newton-Raphson.
//
//Parameters: beta[k][v], k=0.._nbM-1, v=0..nbc-2 (beta[k][nbc-1]=0), stored in a
//vector b of size P=_nbM*(nbc-1) with index p = k*(nbc-1)+v.
//Penalized log-likelihood:
//  f(b) = sum_i [ eta_{V_i}(X_i) - log sum_w exp(eta_w(X_i)) ] - (_ridge/2) ||b||^2
//Gradient:  g_p = sum_i L_k(X_i) (1{V_i=v} - p_v(X_i)) - _ridge b_p
//Opposite of the Hessian (positive definite):
//  H_{p,p'} = sum_i L_k(X_i) L_k'(X_i) p_v(X_i) (1{v=v'} - p_v'(X_i)) + _ridge 1{p=p'}
//Newton step: s = H^{-1} g (Cholesky, Lapack dposv), halved until f increases.
//Initial value: frequencies of the letters in the context (beta_0), beta_k = 0, k>=1.

int Softmax_M::fit_context(long nv, const double * X, const int * V, double ** beta)
{
  int nbc=_alphabet_size;
  int nc=nbc-1;                    //Number of free letters
  int P=_nbM*nc;                   //Number of parameters of the context
  int k,k2,v,v2,p,p2,w;
  long i;
  int iter;
  double f,fnew,step,maxs,m,sum;

  double * b    = new double [P];      //Current parameters
  double * bnew = new double [P];      //Candidate parameters
  double * g    = new double [P];      //Gradient (then Newton step)
  double * H    = new double [P*P];    //Opposite of the Hessian (column-major)
  double * eta  = new double [nbc];
  double * pr   = new double [nbc];
  double * a    = new double [_nbM];

  //==============
  //Initial value
  //==============
  double * cnt = new double [nbc];
  for(v=0;v<nbc;v++)
    {
      cnt[v]=0.5;
    }
  for(i=0;i<nv;i++)
    {
      cnt[V[i]]+=1;
    }
  for(p=0;p<P;p++)
    {
      b[p]=0;
    }
  for(v=0;v<nc;v++)
    {
      b[v]=log(cnt[v]/cnt[nc]);
    }
  delete[] cnt;

  //=====================================================
  //Penalized log-likelihood f(b) (lambda function style)
  //=====================================================
  //eta and pr are computed for the transition i with parameters bb
#define SOFTMAX_M_PROBA(bb)                              \
  legendre(X[i],a);                                      \
  m=0;                                                   \
  for(v=0;v<nc;v++)                                      \
    {                                                    \
      eta[v]=0;                                          \
      for(k=0;k<_nbM;k++)                                \
	{                                                \
	  eta[v]+=bb[k*nc+v]*a[k];                       \
	}                                                \
      if(eta[v]>m) {m=eta[v];}                           \
    }                                                    \
  eta[nc]=0;                                             \
  sum=0;                                                 \
  for(w=0;w<nbc;w++)                                     \
    {                                                    \
      pr[w]=exp(eta[w]-m);                               \
      sum+=pr[w];                                        \
    }                                                    \
  for(w=0;w<nbc;w++)                                     \
    {                                                    \
      pr[w]=pr[w]/sum;                                   \
    }

  f=0;
  for(i=0;i<nv;i++)
    {
      SOFTMAX_M_PROBA(b);
      f+=eta[V[i]]-m-log(sum);
    }
  for(p=0;p<P;p++)
    {
      f-=0.5*_ridge*b[p]*b[p];
    }

  //================
  //Newton-Raphson
  //================
  char uplo='U';
  int nrhs=1;
  int lda=P;
  int ldb=P;
  int info;
  int converged=0;

  for(iter=1;iter<=_max_iter;iter++)
    {
      //Gradient and opposite of the Hessian
      for(p=0;p<P;p++)
	{
	  g[p]=-_ridge*b[p];
	  for(p2=0;p2<P;p2++)
	    {
	      H[p+P*p2]=0;
	    }
	  H[p+P*p]=_ridge;
	}
      for(i=0;i<nv;i++)
	{
	  SOFTMAX_M_PROBA(b);
	  for(k=0;k<_nbM;k++)
	    {
	      for(v=0;v<nc;v++)
		{
		  p=k*nc+v;
		  g[p]+=a[k]*((V[i]==v ? 1.0 : 0.0)-pr[v]);
		  //Upper triangle only (p <= p2)
		  for(k2=k;k2<_nbM;k2++)
		    {
		      for(v2=(k2==k ? v : 0);v2<nc;v2++)
			{
			  p2=k2*nc+v2;
			  H[p+P*p2]+=a[k]*a[k2]*pr[v]*((v==v2 ? 1.0 : 0.0)-pr[v2]);
			}
		    }
		}
	    }
	}

      //Newton step: solve H s = g (g is overwritten by s)
      dposv_(uplo, P, nrhs, H, lda, g, ldb, info);
      if(info!=0)
	{
	  if(VERBOSE)
	    {
	      cout<<"Softmax_M: Cholesky failed (info = "<<info<<")"<<endl;
	    }
	  break;
	}

      //Step halving until the penalized log-likelihood increases
      step=1;
      do
	{
	  for(p=0;p<P;p++)
	    {
	      bnew[p]=b[p]+step*g[p];
	    }
	  fnew=0;
	  for(i=0;i<nv;i++)
	    {
	      SOFTMAX_M_PROBA(bnew);
	      fnew+=eta[V[i]]-m-log(sum);
	    }
	  for(p=0;p<P;p++)
	    {
	      fnew-=0.5*_ridge*bnew[p]*bnew[p];
	    }
	  if(fnew>=f-1e-12*fabs(f))
	    {
	      break;
	    }
	  step=step/2;
	}
      while(step>1e-10);

      //Update
      maxs=0;
      for(p=0;p<P;p++)
	{
	  if(fabs(bnew[p]-b[p])>maxs)
	    {
	      maxs=fabs(bnew[p]-b[p]);
	    }
	  b[p]=bnew[p];
	}
      f=fnew;
      if(maxs<_tol)
	{
	  converged=1;
	  break;
	}
    }
#undef SOFTMAX_M_PROBA

  //Result (reference letter: beta = 0)
  for(k=0;k<_nbM;k++)
    {
      for(v=0;v<nc;v++)
	{
	  beta[k][v]=b[k*nc+v];
	}
      beta[k][nc]=0;
    }

  delete[] b;
  delete[] bnew;
  delete[] g;
  delete[] H;
  delete[] eta;
  delete[] pr;
  delete[] a;

  if(converged==0)
    {
      return -1;
    }
  return iter;
}

//###################################################################################

//Maximum likelihood over the sequences seqs[0..nbs-1] (sum of the log-likelihoods).
//n[s] is the model size of seqs[s] (0: sequence size - 1). Result in TM.

void Softmax_M::fit(int nbs, const Sequence ** seqs, const long * n, double *** TM)
{
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  int u,k,v,s;
  int it;

  //Number of transitions of each context
  long * nv = new long [nbl];
  long * pos = new long [nbl];
  for(u=0;u<nbl;u++)
    {
      nv[u]=0;
      pos[u]=0;
    }
  for(s=0;s<nbs;s++)
    {
      count_visits(*seqs[s],nv);
    }

  //Positions and next letters of the transitions of each context
  double ** X = new double * [nbl];
  int ** V = new int * [nbl];
  for(u=0;u<nbl;u++)
    {
      X[u] = new double [nv[u]+1];
      V[u] = new int [nv[u]+1];
    }
  for(s=0;s<nbs;s++)
    {
      init_visits(*seqs[s],n[s],X,V,pos);
    }

  //Estimation context by context
  double ** beta = new double * [_nbM];
  for(k=0;k<_nbM;k++)
    {
      beta[k] = new double [nbc];
    }
  for(u=0;u<nbl;u++)
    {
      it=fit_context(nv[u],X[u],V[u],beta);
      if(it<0)
	{
	  _nb_not_converged++;
	}
      for(k=0;k<_nbM;k++)
	{
	  for(v=0;v<nbc;v++)
	    {
	      TM[k][u][v]=beta[k][v];
	    }
	}
    }
  if(VERBOSE && (_nb_not_converged>0))
    {
      cout<<"Softmax_M: Newton-Raphson did not converge for "<<_nb_not_converged
	  <<" context(s)"<<endl;
    }

  for(k=0;k<_nbM;k++)
    {
      delete[] beta[k];
    }
  delete[] beta;
  for(u=0;u<nbl;u++)
    {
      delete[] X[u];
      delete[] V[u];
    }
  delete[] X;
  delete[] V;
  delete[] nv;
  delete[] pos;
}

//###################################################################################

// Constructor 1 : 1 sequence.

Softmax_M::Softmax_M(const Sequence & seq, int degree, long n, double ridge): Drifting_Markov(seq,n)
{
  _degree=degree;
  _nbM=degree+1;
  _ridge=ridge;
  _max_iter=100;
  _tol=1e-8;
  _nb_not_converged=0;

  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  _K=_nbM*nbl*(nbc-1);

  alloc_work();

  //Allocation of matrices table
  _TM = new double ** [_nbM];
  alloc_TM(_TM);

  //Maximum likelihood
  const Sequence * seqs[1];
  seqs[0]=&seq;
  long ns[1];
  ns[0]=n;
  fit(1,seqs,ns,_TM);
}

//###################################################################################

// Constructor 2 : mean of many sequences (mean of the coefficients beta).
// Warning: the mean is on the logit scale (coefficients beta), not on Pi_t.

Softmax_M::Softmax_M(const SequenceSet & seqset, int degree, long * n, double ridge): Drifting_Markov(seqset,n)
{
  _degree=degree;
  _nbM=degree+1;
  _ridge=ridge;
  _max_iter=100;
  _tol=1e-8;
  _nb_not_converged=0;

  int i,j,c;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  _K=_nbM*nbl*(nbc-1);

  alloc_work();

  //Allocation of matrices table
  _TM = new double ** [_nbM];
  alloc_TM(_TM);

  //Allocation of matrices table (one sequence)
  double *** TM = new double ** [_nbM];
  alloc_TM(TM);

  //Initialization of matrices table _TM to zero
  init_TM(_TM);

  int ns;
  int nbs=seqset.tell_nb_sequence();
  const Sequence * seqs[1];
  long nsize[1];
  for(ns=0;ns<nbs;ns++)
    {
      seqs[0]=&seqset(ns);
      if(n==NULL)
	{
	  nsize[0]=0;
	}
      else
	{
	  nsize[0]=n[ns];
	}
      fit(1,seqs,nsize,TM);

      //Add TM in _TM
      for(c=0; c<_nbM; c++)
	{
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<nbc;j++)
		{
		  _TM[c][i][j]+= TM[c][i][j];
		}
	    }
	}
    }

  //Divide _TM by the number of sequences
  for(c=0; c<_nbM; c++)
    {
      for(i=0;i<nbl;i++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      _TM[c][i][j]=_TM[c][i][j]/double(nbs) ;
	    }
	}
    }

  for (c=0;c<_nbM;c++)
    {
      delete[] TM[c][0];
      delete[] TM[c];
    }
  delete[] TM;
}

//###################################################################################

//Constructor 3 : sum of many sequences (sum of the log-likelihoods)

Softmax_M::Softmax_M(int degree, const SequenceSet & seqset, long * n, double ridge) : Drifting_Markov(seqset,n)
{
  //Initialization of private members
  _degree=degree;
  _nbM=degree+1;
  _ridge=ridge;
  _max_iter=100;
  _tol=1e-8;
  _nb_not_converged=0;

  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  _K=_nbM*nbl*(nbc-1);

  alloc_work();

  //Allocation of matrices table
  _TM = new double ** [_nbM];
  alloc_TM(_TM);

  int ns;
  int nbs=seqset.tell_nb_sequence();
  const Sequence ** seqs = new const Sequence * [nbs];
  long * nsize = new long [nbs];
  for(ns=0;ns<nbs;ns++)
    {
      seqs[ns]=&seqset(ns);
      if(n==NULL)
	{
	  nsize[ns]=0;
	}
      else
	{
	  nsize[ns]=n[ns];
	}
    }
  fit(nbs,seqs,nsize,_TM);

  delete[] seqs;
  delete[] nsize;
}

//###################################################################################

// Constructor 4 : configuration file

Softmax_M::Softmax_M(char * config_file)
{
  ifstream cf(config_file);
  int method;
  //method = 5
  config_read(cf,method,config_file,"method");
  config_read(cf,_alphabet_size,config_file,"alphabet size");
  config_read(cf,_n,config_file,"model size");
  config_read(cf,_order,config_file,"order");
  config_read(cf,_degree,config_file,"degree");
  config_check_header(config_file,_alphabet_size,_n,_order,_degree);
  _nbM=_degree+1;
  _ridge=0;
  _max_iter=0;
  _tol=0;
  _nb_not_converged=0;

  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));

  _tPi=_alphabet_size * int(pow(double(_alphabet_size),_order));
  _K=_nbM*nbl*(nbc-1);

  alloc_work();

  int i,j;
  int k;

  //Allocation of matrices table
  _TM = new double ** [_nbM];
  alloc_TM(_TM);

  //Reading of TM (coefficients beta)
  for(k=0;k<_nbM;k++)
    {
      for (i=0; i<nbl;i++)
	{
	  for (j=0;j<nbc;j++)
	    {
	      config_read(cf,_TM[k][i][j],config_file,"coefficients of the transition matrices");
	    }
	}
    }

  config_check_end(cf,config_file);
  cf.close();
}

//###################################################################################

// Constructor 5 : copy

Softmax_M::Softmax_M(Softmax_M & C) : Drifting_Markov(C)
{
  int c,i,j;
  _degree = C._degree;
  _nbM = C._nbM;
  _K=C._K;
  _ridge=C._ridge;
  _max_iter=C._max_iter;
  _tol=C._tol;
  _nb_not_converged=C._nb_not_converged;

  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));

  alloc_work();

  //Allocation of matrices table
  _TM = new double ** [_nbM];
  alloc_TM(_TM);

  //Copy
  for(c=0; c<_nbM; c++)
    {
      for(i=0;i<nbl;i++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      _TM[c][i][j] = C._TM[c][i][j];
	    }
	}
    }
}


////////////////
// DESTRUCTOR //
////////////////

//###########################################################################################

Softmax_M::~Softmax_M()
{
  int c;
  for (c=0;c<_nbM;c++)
    {
      delete[] _TM[c][0];
      delete[] _TM[c];
    }
  delete[] _TM;
  delete[] _work_a;
  delete[] _work_p;
}

//===========================================================================================
//===========================================================================================


//Number of parameters
int Softmax_M::nb_param()
{
  return _K;
}

//###########################################################################################

//Number of contexts for which Newton-Raphson did not converge
int Softmax_M::nb_not_converged()
{
  return _nb_not_converged;
}

//###########################################################################################

//Pi[code] at position t
//Begin at 0 and end at _tPi-1

double Softmax_M::Pi(int t, int code)
{
  int nbc=_alphabet_size;
  double Pi_t = Pi(t,code/nbc,code%nbc);
  return Pi_t;
}

//###########################################################################################

//Pi(i,j) at position t
//i is the line number
//j is the column number
//0 <= i < nbl
//0 <= j < nbc
//Pi_t(i,j) = exp(eta_ij(t/n)) / sum_l exp(eta_il(t/n))

double Softmax_M::Pi(int t, int i, int j)
{
  int d1,l;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  double k=fraction(t); // DRIMM 2.8.4: t/n_h for the log-likelihood (-sm), t/n otherwise
  if ((i<0)||(j<0)||(i>=nbl)||(j>=nbc))
    {
      cout<<"Error: code or (i,j) not correct"<<endl;
      return 0;
    }
  if (k>1)
    {
      cout<<"Error: t not correct"<<endl;
      return 0;
    }
  legendre(k,_work_a);
  //eta_il (and its maximum, for numerical stability)
  double m=0;
  for(l=0;l<nbc;l++)
    {
      _work_p[l]=0;
      for(d1=0;d1<_nbM;d1++)
	{
	  _work_p[l]+=_TM[d1][i][l]*_work_a[d1];
	}
      if((l==0)||(_work_p[l]>m))
	{
	  m=_work_p[l];
	}
    }
  //Softmax
  double sum=0;
  for(l=0;l<nbc;l++)
    {
      _work_p[l]=exp(_work_p[l]-m);
      sum+=_work_p[l];
    }
  return _work_p[j]/sum;
}


//###########################################################################################

//Degree
int Softmax_M::degree()
{
  return _degree;
}

//###########################################################################################

//Configuration file (method = 5): coefficients beta_k(u,v) in the basis of the
//shifted Legendre polynomials, one matrix nbl x nbc by k = 0..degree.

int Softmax_M::config_file(ofstream& cf)
{
  int i,j,k;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  int method=5;
  streamsize old_precision=cf.precision(15);

  cf<<method<<endl;
  cf<<_alphabet_size<<endl;
  cf<<_n<<endl;
  cf<<_order<<endl;
  cf<<_degree<<endl;
  cf<<endl;

  for(k=0;k<_nbM;k++)
    {
      for(i=0;i<nbl;i++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      cf<<_TM[k][i][j]<<" ";
	    }
	  cf<<endl;
	}
      cf<<endl;
    }
  cf.precision(old_precision);
  return 1;
}

//###########################################################################################


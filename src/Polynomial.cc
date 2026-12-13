/* Polynomial.cc
 *
 * Copyright (C) 2008 Laboratoire Statistique & Genome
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

#include "Polynomial.h"

//===================================================================================
//===================================================================================

//////////////////
// CONSTRUCTORS //
//////////////////

//###################################################################################


//Initialization of polynom coefficients table

void Polynomial::init_poly()
{
  int i,j;
  //Allocation, initialization of polynom coefficients table
  //(polynom are themselves coefficients of matrices)
  _A= new double * [_nbM];
  _A[0] = new double[_nbM*_nbM];
  for (i=1; i<_nbM; i++)
    {
      _A[i] = _A[i-1]+_nbM;
    }
  for(i=0;i<_nbM;i++)
    {
      for(j=0;j<_nbM;j++)
	{
	  _A[i][j]=0;  
	}
    }
  int d = _nbM-1;
  double ** A = new double*[_nbM];
  A[0] = new double[_nbM*_nbM];
  for (i=1; i<_nbM; i++)
    {
      A[i] = A[i-1]+ _nbM;
    }
  for (i=0;i<_nbM;i++)
    {
      for(j=0;j<_nbM;j++)
	{
	  A[i][j]=pow(double(j)/double(d),double(i));
	}
    }
  for(i=0;i<_nbM;i++)
    {
      _A[i][i]=1;
    }
 
  // Solve of systems to obtain coefficients of t
  int * ipiv = new int[_nbM];
  int N=_nbM, nrhs=N, lda=N, ldb=N, info; 
  dgesv_( N, nrhs, A[0], lda, ipiv, _A[0], ldb, info );

  delete[] A[0];
  delete[] A;
  delete[] ipiv;
}

//###################################################################################


//Initialization of polynom coefficients table

void Polynomial::init_poly(double * pos)
{
  int i,j;
  //Allocation, initialization of polynom coefficients table
  //(polynom are themselves coefficients of matrices)
  _A= new double * [_nbM];
  _A[0] = new double[_nbM*_nbM];
  for (i=1; i<_nbM; i++)
    {
      _A[i] = _A[i-1]+_nbM;
    }
  for(i=0;i<_nbM;i++)
    {
      for(j=0;j<_nbM;j++)
	{
	  _A[i][j]=0;  
	}
    }
  double ** A = new double*[_nbM];
  A[0] = new double[_nbM*_nbM];
  for (i=1; i<_nbM; i++)
    {
      A[i] = A[i-1]+ _nbM;
    }
  for (i=0;i<_nbM;i++)
    {
      for(j=0;j<_nbM;j++)
	{
	  A[i][j]=pow(pos[j],double(i));
	}
    }
  for(i=0;i<_nbM;i++)
    {
      _A[i][i]=1;
    }
 
  // Solve of systems to obtain coefficients of t
  int * ipiv = new int[_nbM];
  int N=_nbM, nrhs=N, lda=N, ldb=N, info; 
  dgesv_( N, nrhs, A[0], lda, ipiv, _A[0], ldb, info );

  delete[] A[0];
  delete[] A;
  delete[] ipiv;
}

//###################################################################################


//Allocation of system matrices

void Polynomial::alloc_table(double *** M, double *** B)
{
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  int i,j,c;

  //Allocation of system matrices
  for(c=0;c<nbl;c++)
    {
      M[c] = new double * [_nbM];
      M[c][0] = new double [_nbM*_nbM];
      for(i=1;i<_nbM;i++)
 	{
 	  M[c][i] = M[c][i-1]+_nbM;
 	}
      for(i=0;i<_nbM;i++)
 	{
 	  for(j=0;j<_nbM;j++)
 	    {
 	      M[c][i][j]=0;
	    } 
  	} 
    }
  for(c=0;c<nbl;c++)
    {
      B[c] = new double * [nbc];
      B[c][0]= new double [nbc*_nbM];
      for(i=1;i<nbc;i++)
	{
	  B[c][i] = B[c][i-1]+ _nbM;
	}
      for(i=0;i<nbc;i++)
 	{
 	  for(j=0;j<_nbM;j++)
 	    {
 	      B[c][i][j]=0;
	    }
	}
    }
}

//###################################################################################

//Initialization of system matrices

void Polynomial::init_table(const Sequence & seq, double *** M, double *** B, long ns)
{
  int k,lo,ha; 
  int nbc=_alphabet_size;
  int i,j;

  long size= seq.tell_length();
  double * a = new double [_nbM];
  
  //Order 0 Markov model  
  if(_order==0)
    { 
      //nd = model size n = sequence size - 1 (DRIMM 2.8.1: 2.8 used n - 1 when -n was given)
      double nd=double(ns);
      if(!_model_size_given)
	{     
	  nd=double(size-1);
	}
      //double nd=double(size-1);
      int v,cpt;
      double kd;
      //for(k=_order;(long)(k)<_n;k++)
      for(k=_order;(long)(k)<size;k++)
	{ 
	  kd=double(k);
	  //Ai(t)
	  for(i=0;i<_nbM;i++)
	    {
	      a[i]=0;
	      for(j=0;j<_nbM;j++)
		{
		  a[i]+=_A[i][j]*pow(kd/nd,j);
		}
	    }
	  //Matrices
	  cpt=0;
	  for(ha=0;ha<_nbM;ha++)
	    {
	      for(lo=0;lo<_nbM;lo++)
		{
		  M[cpt][ha][lo]+=a[ha]*a[lo];
		}
	    }	   
	  for(v=0;v<nbc;v++)
	    {
	      if(v==seq.tell_int(k))
		{
		  for(ha=0;ha<_nbM;ha++)
		    {
		      B[cpt][v][ha]+=a[ha];
		    }
		}
	    }	    	     
	}
    }
  else
    {
      //Code of words of size _order between ud and uf
      int ud=0;
      for(i=1;i<_order;i++)
	{
	  ud+=int(pow(double(_alphabet_size),i));
	}  
      int uf=ud+int(pow(double(_alphabet_size),i));
  
      //nd = model size n = sequence size - 1 (DRIMM 2.8.1: 2.8 used n - 1 when -n was given)
      double nd=double(ns);
      if(!_model_size_given)
	{     
	  nd=double(size-1);
	}
 
      //double nd=double(size-1);
       int u,v,cpt;
      double kd;
      //for(k=_order;(long)(k)<_n;k++)
      //for(k=_order;(long)(k)<(size -1);k++)
      for(k=_order;(long)(k)<size;k++)
	{ 
	  kd=double(k);
	  //Ai(t)
	  for(i=0;i<_nbM;i++)
	    {
	      a[i]=0;
	      for(j=0;j<_nbM;j++)
		{
		  a[i]+=_A[i][j]*pow(kd/nd,j);
		}
	    }
 
	  //Matrices
	  cpt=0;
	  for(u=ud;u<uf;u++)
	    {
	      if(u == seq.tell_code(k)/_alphabet_size-1)
		{
		  for(ha=0;ha<_nbM;ha++)
		    {
		      for(lo=0;lo<_nbM;lo++)
			{
			  M[cpt][ha][lo]+=a[ha]*a[lo];
			}
		    }	   
		  for(v=0;v<nbc;v++)
		    {
		      if(v==seq.tell_int(k))
			{
			  for(ha=0;ha<_nbM;ha++)
			    {
			      B[cpt][v][ha]+=a[ha];
			    }
			}
		    }	    	     
		}
	      cpt++;
	    } 
	}
    }
 
  delete[] a; 
}

//###################################################################################

//Solve of the system MX=B

void Polynomial::solve_systeme(double *** M, double *** B)
{
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  int i;
  //Lapack solve (matrix is not positive definite) 
  char uplo = 'U'; 
  int N=_nbM; 
  int nrhs=nbc; 
  int lda=N;
  int ldb=N;
  int lwork;
  int info;
  double * work;
  int * ipiv = new int[_nbM];
  for(i=0;i<nbl;i++)
    {
      //Computing of lwork
      work=new double [_nbM];
      lwork=-1;
      dsysv_(uplo, N, nrhs, M[i][0], lda, ipiv, B[i][0], ldb, work, lwork, info);
      lwork=int(work[0]);
      delete[] work;

      work = new double [lwork];
      //Solve
      dsysv_(uplo, N, nrhs, M[i][0], lda, ipiv, B[i][0], ldb, work, lwork, info);
      delete[] work;
    }
  delete[] ipiv;
}

//###################################################################################

void Polynomial::normalize_TM(double *** TM)
{
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  int i,j,c;
  double sum;
  for(c=0;c<_nbM;c++)
    {
      for(i=0;i<nbl;i++)
	{
	  sum=0;
	  for(j=0;j<nbc;j++)
	    {
	      if (TM[c][i][j] > 0) {TM[c][i][j] = TM[c][i][j];} else {TM[c][i][j] = 0;}
	      sum+=TM[c][i][j];
	    }
	  for(j=0;j<nbc;j++)
	    {
	      TM[c][i][j]=TM[c][i][j]/sum;
	    }
	}
    }
}

//###################################################################################

//Allocation of matrices table
void Polynomial::alloc_TM(double *** TM) 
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

//Initialization of matrices table _TM to zero
void Polynomial::init_TM(double *** TM) 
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

// Constructor 1 : 1 sequence.

Polynomial::Polynomial
(const Sequence & seq, int degree, long n)
  : Drifting_Markov(seq,n)
{
  _degree=degree;
  _nbM=degree+1; 
 
  int i,j,c;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  _K=_nbM*nbl*(nbc-1); 
 
  //Allocation of matrices table
  _TM = new double ** [_nbM];
  alloc_TM(_TM);
  init_poly();
 
  //System
  double *** M = new double ** [nbl];
  double *** B = new double ** [nbl];
  alloc_table(M,B);
  if(n==0)
    {
      init_table(seq,M,B,_n);
    }
  else
    {
      init_table(seq,M,B,n);
    }
  solve_systeme(M,B);
 

  for(c=0;c<nbl;c++)
    {
      for(i=0;i<nbc;i++)
 	{
 	  for(j=0;j<_nbM;j++)
 	    {
	      _TM[j][c][i]= B[c][i][j];
	    }
	}
    }

  normalize_TM(_TM);
 
   for (i=0;i<nbl;i++)
     {
       delete[] M[i][0];
       delete[] M[i];
       delete[] B[i][0];
       delete[] B[i];
     }
   delete[] M;
   delete[] B;

}
//###################################################################################

// Constructor 2 : mean of many sequences (mean Pi_t).

Polynomial::Polynomial
(const SequenceSet & seqset, int degree, long * n)
  : Drifting_Markov(seqset,n)
{

  _degree=degree;
  _nbM=degree+1; 
 
  int i,j,c;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  _K=_nbM*nbl*(nbc-1); 

  //Allocation of matrices table
  _TM = new double ** [_nbM];
  alloc_TM(_TM);

  //Allocation of matrices table
  double *** TM = new double ** [_nbM];
  alloc_TM(TM);

  //Initialization of matrices table _TM to zero
  init_TM(_TM);

  //Coefficients
  init_poly();

  //Loop on sequences
  int ns;
  int nbs=seqset.tell_nb_sequence(); 

  for(ns=0;ns<nbs;ns++)
    {      
      double *** M = new double ** [nbl];
      double *** B = new double ** [nbl];
      alloc_table(M,B);
      if(n==NULL)
	{
	  init_table(seqset(ns),M,B,_n);
   	}
      else
	{
	  init_table(seqset(ns),M,B,n[ns]);
	}
      solve_systeme(M,B);

      for(c=0;c<nbl;c++)
	{
	  for(i=0;i<nbc;i++)
	    {
	      for(j=0;j<_nbM;j++)
		{
		  TM[j][c][i]= B[c][i][j];
		}
	    }
	}
          
      //normalize_TM(TM);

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

      for (i=0;i<nbl;i++)
	{
	  delete[] M[i][0];
	  delete[] M[i];
	  delete[] B[i][0];
	  delete[] B[i];
	}
      delete[] M;
      delete[] B;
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
  
  normalize_TM(_TM);

  //DRIMM 2.7: TM[c] and TM were not freed (memory leak)
  for (c=0;c<_nbM;c++)
    {
      delete[] TM[c][0];
      delete[] TM[c];
    }
  delete[] TM;
}

//###################################################################################

//Constructor 3 : sum of many sequences (Sum over sequences)


Polynomial::Polynomial
(int degree, const SequenceSet & seqset, long * n)
  : Drifting_Markov(seqset,n)
{
  //Initialization of private members
  _degree=degree;
  _nbM=degree+1; 

  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  int i,j,c;
  _K=_nbM*nbl*(nbc-1); 

  //Allocation of matrices table
  _TM = new double ** [_nbM];
  alloc_TM(_TM);
 
  //Coefficients
  init_poly();

  double *** M = new double ** [nbl];
  double *** B = new double ** [nbl];
  alloc_table(M,B);


  int ns;
  int nbs=seqset.tell_nb_sequence(); 
  for(ns=0;ns<nbs;ns++)
    {  
      if(n==NULL)
	{
	  init_table(seqset(ns),M,B,_n);
   	}
      else
	{
	  init_table(seqset(ns),M,B,n[ns]);
	}
     }
  solve_systeme(M,B);

  for(c=0;c<nbl;c++)
    {
      for(i=0;i<nbc;i++)
	{
	  for(j=0;j<_nbM;j++)
	    {
	      _TM[j][c][i]= B[c][i][j];
	    }
	}
    }

  normalize_TM(_TM);

  for (i=0;i<nbl;i++)
    {
      delete[] M[i][0];
      delete[] M[i];
      delete[] B[i][0];
      delete[] B[i];
    }
  delete[] M;
  delete[] B;  
}

//###################################################################################

// Constructor 4 : configuration file

Polynomial::Polynomial(char * config_file)
{
  ifstream cf(config_file);
  int method;
  //method = 0
  config_read(cf,method,config_file,"method");
  config_read(cf,_alphabet_size,config_file,"alphabet size");
  config_read(cf,_n,config_file,"model size");
  config_read(cf,_order,config_file,"order");
  config_read(cf,_degree,config_file,"degree");
  config_check_header(config_file,_alphabet_size,_n,_order,_degree);
  _nbM=_degree+1;;
  
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));

  _tPi=_alphabet_size * int(pow(double(_alphabet_size),_order));
  _K=_nbM*nbl*(nbc-1); 

  int i,j;
  int k; 
     
   //Allocation of matrices table
  _TM = new double ** [_nbM];
  alloc_TM(_TM);

  //Reading of TM
  double * pos= new double [_nbM];
  for(k=0;k<_nbM;k++)
    {
      config_read(cf,pos[k],config_file,"position of a matrix");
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

  init_poly(pos);

  delete[] pos;
}

//###################################################################################

// Constructor 5 : copy 

Polynomial::Polynomial(Polynomial & C) : Drifting_Markov(C)
{
  int c,i,j;
  _degree = C._degree;
  _nbM = C._nbM;
  _K=C._K; 

  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order)); 

  //Allocation of matrices table
  _TM = new double ** [_nbM];
  alloc_TM(_TM);
  
  init_poly();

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

//Polynomial::~Polynomial(){}
Polynomial::~Polynomial()
{
  int c;
  for (c=0;c<_nbM;c++)
    {
      delete[] _TM[c][0];
      delete[] _TM[c];
    }
  delete[] _TM; 
  delete[] _A[0];
  delete[] _A;
}

//===========================================================================================
//===========================================================================================


//###########################################################################################
//Number of parameters
int Polynomial::nb_param()
{
  return _K;
}

//###########################################################################################
 
//Quadratic distance between this._TM and C._TM
void Polynomial::mean_distance(Polynomial & C)
{
  //No comparaisons if not the same order
  if((_tPi!=C._tPi)||(_nbM!=C._nbM))
    { 
      cout<<"==============================================================="<<endl;
      cout<<"                         mean_distance                         "<<endl;
      cout<<"                                                               "<<endl;
      cout<<"          Error : Not the same order, not comparable           "<<endl;
      cout<<"==============================================================="<<endl;
    }
  else
    {
      int c,i,j;
      double D1=0, D2=0; 
      int nbc=_alphabet_size;
      int nbl= int(pow(double(_alphabet_size),_order));
      for(c=0;c<_nbM;c++)
	{
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<nbc;j++)
		{
		  D1+=abs(_TM[c][i][j]-C._TM[c][i][j]);
		  D2+=pow(_TM[c][i][j]-C._TM[c][i][j],double(2));
		}
	    }
	}
      double ne = double(_nbM*nbl*nbc);
      cout<<"   Sum             = "<<D1<<endl;
      cout<<"   Mean            = "<<D1/ne<<endl;
      cout<<"   Sum of squares  = "<<D2<<endl;
      cout<<"   Mean of squares = "<<D2/ne<<endl;
    }
}

//###########################################################################################

//Pi[code] at position t 
//Begin at 0 and end at _tPi-1

double Polynomial::Pi(int t, int code)
{
  int nbc=_alphabet_size;
  
  //if (code > 15)
  //  {
  //cout<<endl<<"code = "<<code<<endl;
  //  }
  double Pi_t = Pi(t,code/nbc,code%nbc);
  return Pi_t;
}

//###########################################################################################

//Pi(i,j) at position t
//i is the line number
//j is the column number
//0 <= i < nbl
//0 <= j < nbc

double Polynomial::Pi(int t, int i, int j)
{
  double Pi_t;
  int d1,d2,l;
  int nbc= _alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));  
  //Warning: we divide by sequence size - 1 
  //Warning convert double to int...
  double k;
  //if(_n%2==1)
  //  {
  //    k=double(t)/double(_n-1);
  //  }
  //else
  //  {
  k=fraction(t); // DRIMM 2.8.4: t/n_h for the log-likelihood (-sm), t/n otherwise
  //  }
  if ((i<0)||(j<0)||(i>=nbl)||(j>=nbc))
    {
      cout<<"Error: code or (i,j) not correct"<<endl;
      //cout<<endl<<"alphabet_size, i,j,nbl,nbc,_order "<<_alphabet_size<<", "<<i<<", "<<j<<", "<<nbl<<", "<<nbc<<", "<<_order<<endl;
      return 0;
    }
  if (k>1)
    {
      cout<<"Error: t not correct"<<endl;
      return 0;
    }
  double * vect = new double [nbc];
  double sum;
  sum=0;
  for(l=0;l<nbc;l++)
    {	  
      vect[l]=0;
      for(d1=0;d1<_nbM;d1++)
	{
	  for(d2=0;d2<_nbM;d2++)
	    {
	      vect[l]+=_A[d1][d2]*_TM[d1][i][l]*pow(k,double(d2));
	    }
	}
      //Normalization
      if ( vect[l] > 0) {  vect[l]= vect[l];} else { vect[l] = 0;}      
      //vect[l]=abs(vect[l]); 
      sum+=vect[l];
    }
  for(l=0;l<nbc;l++)
    {
      vect[l]=vect[l]/sum;
    }
  Pi_t=vect[j];     
  
  delete[] vect;
  return Pi_t;
}


//###########################################################################################

//Degree
int Polynomial::degree()
{
  return _degree;
}

//###########################################################################################

// int Polynomial::config_file(ofstream& cf)
// {
//   int i,j,k,t;
//   int nbc=_alphabet_size;
//   int nbl= int(pow(double(_alphabet_size),_order));
//   int method=0;

//   cf<<method<<endl;
//   cf<<_alphabet_size<<endl;
//   cf<<_n<<endl;
//   cf<<_order<<endl;
//   cf<<_degree<<endl;
//   cf<<endl;

//   int div;
//   if(_nbM==1)
//     {
//       div=1;
//     }
//   else
//     {
//       div=_nbM-1;
//     }

//   for(k=0;k<_nbM;k++)
//     {
//       cf<<double(k)/double(div)<<endl;
//       for (i=0; i<nbl;i++)
// 	{
// 	  for (j=0;j<nbc;j++)
// 	    {
// 	      //Warning sequence size - 1 
// 	      //Warning convert double to int...
//  	      if(_n%2==1)
//  		{
// 		  t=int(double(k)*double(_n-1)/double(div));
//  		}
//  	      else
//  		{
//  		  t=int(double(k)*double(_n)/double(div));
//  		}
// 	      cf<<Pi(t,i,j)<<" ";
// 	    }
// 	  cf<<endl;
// 	}
//       cf<<endl;
//     }
//   return 1;
// }

// //###########################################################################################

//###########################################################################################

// In order to sum to one at each line of the transition matrix

int Polynomial::config_file(ofstream& cf)
{
  int i,j,k,t;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  int method=0;
  double s; 

  cf<<method<<endl;
  cf<<_alphabet_size<<endl;
  cf<<_n<<endl;
  cf<<_order<<endl;
  cf<<_degree<<endl;
  cf<<endl;

  int div;
  if(_nbM==1)
    {
      div=1;
    }
  else
    {
      div=_nbM-1;
    }

  for(k=0;k<_nbM;k++)
    {
      cf<<double(k)/double(div)<<endl;
      for (i=0; i<nbl;i++)
	{
          s=0;
	  for (j=0;j<nbc-1;j++)
	    {
	      //Warning sequence size - 1 
	      //Warning convert double to int...
 	      if(_n%2==1)
 		{
		  t=int(double(k)*double(_n-1)/double(div));
 		}
 	      else
 		{
 		  t=int(double(k)*double(_n)/double(div));
 		}
	      cf << std::setprecision(8) << round(100000000*Pi(t,i,j))/100000000<<" ";
	      s+=round(100000000*Pi(t,i,j))/100000000;
	    }	
	  cf << std::setprecision(8) << 1-s <<" ";
  	  cf<<endl;
	}
      cf<<endl;
    }
  return 1;
}

//###########################################################################################


#include "Polynomial.h"

//===================================================================================
//===================================================================================

//////////////////
// CONSTRUCTORS //
//////////////////

//###################################################################################

// Memory allocation and initialization of private members except:
// 1) Matrices table _TM
// 2) Coefficients table
// ie Pi_t!!! 

Polynomial::Polynomial
(const Sequence & seq, int degree, bool Esperance, bool Variance)
: Drifting_Markov(seq)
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
  for(c=0;c<_nbM;c++)
    {
      _TM[c] = new double * [nbl];
      _TM[c][0]= new double [nbl*nbc];
      for(i=1;i<nbl;i++)
	{
	  _TM[c][i] = _TM[c][i-1]+ nbc;
	}
    }
  
  //Allocation of polynom coefficients table
  //(polynom are themselves coefficients of matrices)
  _A= new double * [_nbM];
  _A[0] = new double[_nbM*_nbM];
  for (i=1; i<_nbM; i++)
    {
      _A[i] = _A[i-1]+_nbM;
    }
  
  //Initialization  of polynom coefficients table
  for(i=0;i<_nbM;i++)
    {
      for(j=0;j<_nbM;j++)
	{
	  _A[i][j]=0;  
	}
    }
  //Initialization of expectation table
  _E = new double ** [_nbM];
  for(c=0;c<_nbM;c++)
    {
      _E[c] = new double * [nbl];
      _E[c][0]= new double [nbl*nbc];
      for(j=0;j<nbc;j++)
	{
	  _E[c][0][j]= 0;
	}
      for(i=1;i<nbl;i++)
	{
	  _E[c][i] = _E[c][i-1]+ nbc;
	  for(j=0;j<nbc;j++)
	    {
	      _E[c][i][j]= 0;
	    }
	}
    }

  //Initialization of variance table
  _V = new double ** [_nbM];
  for(c=0;c<_nbM;c++)
    {
      _V[c] = new double * [nbl];
      _V[c][0]= new double [nbl*nbc];
      for(j=0;j<nbc;j++)
	{
	  _V[c][0][j]= 0;
	}
      for(i=1;i<nbl;i++)
	{
	  _V[c][i] = _V[c][i-1]+ nbc;
	  for(j=0;j<nbc;j++)
	    {
	      _V[c][i][j]= 0;
	    }
	}
    } 
  int k,lo,ha; 
  int d = _nbM-1;
     
  //==============================================================
  // Solve of systems to obtain coefficients of t
  //==============================================================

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
     
  //_A is the X of AX=B, at the beginning X is B.
  for(i=0;i<_nbM;i++)
    {
      _A[i][i]=1;
    }
 
  //fortran  resolution 
  int * ipiv = new int[_nbM];
  int N=_nbM, nrhs=N, lda=N, ldb=N, info; 
  dgesv_( N, nrhs, A[0], lda, ipiv, _A[0], ldb, info );

  delete[] A[0];
  delete[] A;
  delete[] ipiv;

 
  //==============================================================
  // Solve of systems to obtain matrices table
  //==============================================================
  // M and B allocation
 
  int tm=_nbM*_nbM;
  double *** M = new double ** [nbl];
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
  double *** B = new double ** [nbl];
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

  //Allocation of Ai(t)
  double * a = new double [_nbM];
  
  //Order 0 Markov model  
  if(_order==0)
    { 
      //Warning nd = sequence size - 1
      double nd=double(_n-1);
      int u,v,cpt;
      double kd;
      for(k=_order;k<_n;k++)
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
      
      //Warning nd = sequence size - 1
      double nd=double(_n-1);
      int u,v,cpt;
      double kd;
      for(k=_order;k<_n;k++)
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

  //Lapack solve (matrix is not positive definite) 
  char uplo = 'U'; N=_nbM, nrhs=nbc, lda=N, ldb=N,info;
  int lwork;
  double * work;
  ipiv = new int[_nbM];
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

  //Renormalization
  double sum;
  for(c=0;c<_nbM;c++)
    {
      for(i=0;i<nbl;i++)
   	{
   	  sum=0;
   	  for(j=0;j<nbc;j++)
   	    {
  	      _TM[c][i][j]=abs(_TM[c][i][j]);
   	      sum+=_TM[c][i][j];
	    }
   	  for(j=0;j<nbc;j++)
   	    {
  	      _TM[c][i][j]=_TM[c][i][j]/sum;
   	    }
   	}
    }
   
  if(Esperance)
    {
      esperance_point();
    } 
  if(Variance)
     {
       variance_point();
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
   delete[] a; 


}
//###################################################################################

//Mean Pi_t

// Memory allocation and initialization of private members except:
// 1) Matrices table _TM
// 2) Coefficients table
// ie Pi_t!!! 

Polynomial::Polynomial
(const SequenceSet & seqset, int degree, bool Esperance, bool Variance)
: Drifting_Markov(seqset)
{
  int i,j,c;

  //Initialization of private members
  _degree=degree;
  _nbM=degree+1; 

  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));

  _K=_nbM*nbl*(nbc-1); 

  //Allocation of matrices table
  _TM = new double ** [_nbM];
  for(c=0;c<_nbM;c++)
    {
      _TM[c] = new double * [nbl];
      _TM[c][0]= new double [nbl*nbc];
      for(i=1;i<nbl;i++)
	{
	  _TM[c][i] = _TM[c][i-1]+ nbc;
	}
    }
  
  //Allocation of polynom coefficients table
  //(polynom are themselves coefficients of matrices)
  _A= new double * [_nbM];
  _A[0] = new double[_nbM*_nbM];
  for (i=1; i<_nbM; i++)
    {
      _A[i] = _A[i-1]+_nbM;
    }
  
  //Initialization  of polynom coefficients table
  for(i=0;i<_nbM;i++)
    {
      for(j=0;j<_nbM;j++)
	{
	  _A[i][j]=0;  
	}
    }
  //Initialization of expectation table
  _E = new double ** [_nbM];
  for(c=0;c<_nbM;c++)
    {
      _E[c] = new double * [nbl];
      _E[c][0]= new double [nbl*nbc];
      for(j=0;j<nbc;j++)
	{
	  _E[c][0][j]= 0;
	}
      for(i=1;i<nbl;i++)
	{
	  _E[c][i] = _E[c][i-1]+ nbc;
	  for(j=0;j<nbc;j++)
	    {
	      _E[c][i][j]= 0;
	    }
	}
    }

  //Initialization of variance table
  _V = new double ** [_nbM];
  for(c=0;c<_nbM;c++)
    {
      _V[c] = new double * [nbl];
      _V[c][0]= new double [nbl*nbc];
      for(j=0;j<nbc;j++)
	{
	  _V[c][0][j]= 0;
	}
      for(i=1;i<nbl;i++)
	{
	  _V[c][i] = _V[c][i-1]+ nbc;
	  for(j=0;j<nbc;j++)
	    {
	      _V[c][i][j]= 0;
	    }
	}
    }


  int ns;
  int nbs=seqset.tell_nb_sequence(); 
  int d = _nbM-1;
  
  //Allocation of matrices table
  double *** TM = new double ** [_nbM];
  for(c=0;c<_nbM;c++)
    {
      TM[c] = new double * [nbl];
      TM[c][0]= new double [nbl*nbc];
      for(i=1;i<nbl;i++)
	{
	  TM[c][i] = TM[c][i-1]+ nbc;
	}
    }
  //Initialization of matrices table _TM to zero
  for(c=0; c<_nbM; c++)
    {  
      for(i=0;i<nbl;i++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      _TM[c][i][j] = 0;
	    }
	}
    }

  //==============================================================
  // Solve of systems to obtain coefficients of t
  //==============================================================
    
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
     
  //_A is the X of AX=B, at the beginning X is B.
  for(i=0;i<_nbM;i++)
    {
      _A[i][i]=1;
    }
 
  
  //fortran  resolution 
  int * ipiv = new int[_nbM];
  int N=_nbM, nrhs=N, lda=N, ldb=N, info; 
  dgesv_( N, nrhs, A[0], lda, ipiv, _A[0], ldb, info );

  delete[] A[0];
  delete[] A;
  delete[] ipiv;


  for(ns=0;ns<nbs;ns++)
    {
      int i,j,k,lo,ha,c; 

      //==============================================================
      // Solve of systems to obtain matrices table
      //==============================================================
      // M and B allocation
     
      int tm=_nbM*_nbM;
      double *** M = new double ** [nbl];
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
      double *** B = new double ** [nbl];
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

      //Allocation of Ai(t)
      double * a = new double [_nbM];
  
      //Order 0 Markov model
      if(_order==0)
	{ 
	  //Warning nd = sequence size - 1
	  double nd=double(_n-1);
	  int u,v,cpt;
	  double kd;
	  for(k=_order;k<_n;k++)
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
		  if(v==seqset(ns).tell_int(k))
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
	  
	  //Warning nd = sequence size - 1
	  double nd=double(_n-1);
	  int u,v,cpt;
	  double kd;
	  for(k=_order;k<_n;k++)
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
		  if(u == seqset(ns).tell_code(k)/_alphabet_size-1)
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
			  if(v==seqset(ns).tell_int(k))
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

      //Lapack solve (matrix is not positive definite) 
      char uplo = 'U'; N=_nbM, nrhs=nbc, lda=N, ldb=N,info;
      int lwork;
      double * work;
      ipiv = new int[_nbM];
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

      //Renormalization
      double sum;
      for(c=0;c<_nbM;c++)
	{
	  for(i=0;i<nbl;i++)
	    {
	      sum=0;
	      for(j=0;j<nbc;j++)
		{
		  TM[c][i][j]=abs(TM[c][i][j]);
		  sum+=TM[c][i][j];
 		}
	      for(j=0;j<nbc;j++)
		{
 		  TM[c][i][j]=TM[c][i][j]/sum;
		}
	    }
	}
      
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
      delete[] a; 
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
      
  //Renormalization
  double sum;
  for(c=0;c<_nbM;c++)
    {
      for(i=0;i<nbl;i++)
	{
	  sum=0;
	  for(j=0;j<nbc;j++)
	    {
	      _TM[c][i][j]=abs(_TM[c][i][j]);
	      sum+=TM[c][i][j];
	    }
	  for(j=0;j<nbc;j++)
	    {
	      _TM[c][i][j]=_TM[c][i][j]/sum;
	    }
	}
    }
  for (c=0;c<_nbM;c++)
    {
      delete[] TM[c][0];
    }

  if(Esperance)
    {
      esperance_point();
    }
  if(Variance)
    {
      variance_point();
    } 
}

//====================================================================================
//====================================================================================

Polynomial::Polynomial(char * config_file)
{
  ifstream cf(config_file);
  int method;
  //method = 0
  cf>>method;
  cf>>_alphabet_size;
  cf>>_n;
  cf>>_order;
  cf>>_degree;
  _nbM=_degree+1;;
  
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));

  _tPi=_alphabet_size * int(pow(double(_alphabet_size),_order));
  _K=_nbM*nbl*(nbc-1); 

  int c,i,j;
  int k,lo,ha; 
     
   //Allocation of matrices table
  _TM = new double ** [_nbM];
  for(c=0;c<_nbM;c++)
    {
      _TM[c] = new double * [nbl];
      _TM[c][0]= new double [nbl*nbc];
      for(i=1;i<nbl;i++)
	{
	  _TM[c][i] = _TM[c][i-1]+ nbc;
	}
    }

  //Reading of TM
  double * pos= new double [_nbM];
  for(k=0;k<_nbM;k++)
    {
      cf>>pos[k];
      for (i=0; i<nbl;i++)
	{
	  for (j=0;j<nbc;j++)
	    {
	      cf>>_TM[k][i][j];
	    }	  
	}
    }
  
  //Allocation of polynom coefficients table
  //(polynom are themselves coefficients of matrices)
  _A= new double * [_nbM];
  _A[0] = new double[_nbM*_nbM];
  for (i=1; i<_nbM; i++)
    {
      _A[i] = _A[i-1]+_nbM;
    }

  //Initialization  of polynom coefficients table
  for(i=0;i<_nbM;i++)
    {
      for(j=0;j<_nbM;j++)
	{
	  _A[i][j]=0;  
	}
    }
   //Initialization of expectation table
  _E = new double ** [_nbM];
  for(c=0;c<_nbM;c++)
    {
      _E[c] = new double * [nbl];
      _E[c][0]= new double [nbl*nbc];
      for(j=0;j<nbc;j++)
	{
	  _E[c][0][j]= 0;
	}
      for(i=1;i<nbl;i++)
	{
	  _E[c][i] = _E[c][i-1]+ nbc;
	  for(j=0;j<nbc;j++)
	    {
	      _E[c][i][j]= 0;
	    }
	}
    }

  //Initialization of variance table
  _V = new double ** [_nbM];
  for(c=0;c<_nbM;c++)
    {
      _V[c] = new double * [nbl];
      _V[c][0]= new double [nbl*nbc];
      for(j=0;j<nbc;j++)
	{
	  _V[c][0][j]= 0;
	}
      for(i=1;i<nbl;i++)
	{
	  _V[c][i] = _V[c][i-1]+ nbc;
	  for(j=0;j<nbc;j++)
	    {
	      _V[c][i][j]= 0;
	    }
	}
    } 
  cf.close();



  
  //==============================================================
  // Solve of systems to obtain coefficients of t
  //==============================================================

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
     
  //_A is the X of AX=B, at the beginning X is B.
  for(i=0;i<_nbM;i++)
    {
      _A[i][i]=1;
    }
 
  //fortran  resolution  
  int * ipiv = new int[_nbM];
  int N=_nbM, nrhs=N, lda=N, ldb=N, info; 
  dgesv_( N, nrhs, A[0], lda, ipiv, _A[0], ldb, info );

  delete[] A[0];
  delete[] A;
  delete[] ipiv;
  delete[] pos;
}


//====================================================================================
//====================================================================================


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
  for(c=0;c<_nbM;c++)
    {
      _TM[c] = new double * [nbl];
      _TM[c][0]= new double [nbl*nbc];
      for(i=1;i<nbl;i++)
	{
	  _TM[c][i] = _TM[c][i-1]+ nbc;
	}
    }
  
  //Allocation of polynom coefficients table
  //(polynom are themselves coefficients of matrices)
  _A= new double * [_nbM];
  _A[0] = new double[_nbM*_nbM];
  for (i=1; i<_nbM; i++)
    {
      _A[i] = _A[i-1]+_nbM;
    }
  
  //Allocation of expectation table
  _E = new double ** [_nbM];
  for(c=0;c<_nbM;c++)
    {
      _E[c] = new double * [nbl];
      _E[c][0]= new double [nbl*nbc];
      for(i=1;i<nbl;i++)
	{
	  _E[c][i] = _E[c][i-1]+ nbc;
	}
    }

  //Allocation of variance table
  _V = new double ** [_nbM];
  for(c=0;c<_nbM;c++)
    {
      _V[c] = new double * [nbl];
      _V[c][0]= new double [nbl*nbc];
      for(i=1;i<nbl;i++)
	{
	  _V[c][i] = _V[c][i-1]+ nbc;
	}
    } 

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
  //Copy
  for(i=0;i<_nbM;i++)
    {
      for(j=0;j<_nbM;j++)
	{
	  _A[i][j] = C._A[i][j];
	}
    }
  //Copy
  for(c=0; c<_nbM; c++)
    {  
      for(i=0;i<nbl;i++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      _E[c][i][j] = C._E[c][i][j];
	    }
	}
    }
  //Copy
  for(c=0; c<_nbM; c++)
    {  
      for(i=0;i<nbl;i++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      _V[c][i][j] = C._V[c][i][j];
	    }
	}
    }
}



//===========================================================================================
//===========================================================================================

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
      delete[] _E[c][0];
      delete[] _E[c];
      delete[] _V[c][0];
      delete[] _V[c];
    }
  delete[] _TM; 
  delete[] _E; 
  delete[] _V;
  delete[] _A[0];
  delete[] _A;
}


//###########################################################################################

//###########################################################################################

int Polynomial::esperance_point()
{ 
  if(VERBOSE)
    {
      cout<<"     Calcul de l'espérance..."<<endl;
    }
  return 0;
}

//##########################################################################################

int Polynomial::variance_point()
{ 
  if(VERBOSE)
    {
      cout<<"     Calcul de la variance..."<<endl;
    }
  return 0;
}

//###########################################################################################
//Number of parameters
int Polynomial::nb_param()
{
  return _K;
}

//###########################################################################################


//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
 
//Quadratic distance between this._TM and C._TM
int Polynomial::mean_distance(Polynomial & C)
{
  //No comparaisons if not the same order
  if((_tPi!=C._tPi)||(_nbM!=C._nbM))
    { 
      cout<<"==============================================================="<<endl;
      cout<<"                         mean_distance                         "<<endl;
      cout<<"                                                               "<<endl;
      cout<<"          Error : Not the same order, not comparable           "<<endl;
      cout<<"==============================================================="<<endl;
      return -1;
    }
  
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
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


//###########################################################################################

//Pi[code] at position t 
//Begin at 0 and end at _tPi-1

double Polynomial::Pi(int t, int code)
{
  double Pi_t;
  int d1,d2,j;
  //Warning: we divide by sequence size - 1
  //Warning convert double to int...
  double k;
  if(_n%2==1)
    {
      k=double(t)/double(_n-1);
    }
  else
    {
      k=double(t)/double(_n);
    }
  int nbc=_alphabet_size;
  if ((code>_tPi)||(k>1))
    {
      cout<<"Error: code not correct or t not correct"<<endl;
      return 0;
    }
  else
    { 
      double * vect = new double [nbc];
      double sum;
      sum=0;
      for(j=0;j<nbc;j++)
	{	  
	  vect[j]=0;
	  for(d1=0;d1<_nbM;d1++)
	    {
	      for(d2=0;d2<_nbM;d2++)
		{
		  vect[j]+=_A[d1][d2]*_TM[d1][code/nbc][j]*pow(k,double(d2));
		}
	    }
 	  //Normalization
 	  vect[j]=abs(vect[j]);
 	  sum+=vect[j];
	}
       for(j=0;j<nbc;j++)
 	{
 	  vect[j]=vect[j]/sum;
 	}
      Pi_t=vect[code%nbc];  

      delete[] vect;
      return Pi_t;
    } 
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
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));  
  //Warning: we divide by sequence size - 1 
  //Warning convert double to int...
  double k;
  if(_n%2==1)
    {
      k=double(t)/double(_n-1);
    }
  else
    {
      k=double(t)/double(_n);
    }
  if ((i<0)||(j<0)||(i>=nbl)||(j>=nbc)||(k>1))
    {
      cout<<"Error: (i,j) not correct or t not correct"<<endl;
      return 0;
    }
  else
    {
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
  	  vect[l]=abs(vect[l]);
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
}


//###########################################################################################

//Degree
int Polynomial::degree()
{
  return _degree;
}

//===========================================================================================

int Polynomial::config_file(ofstream& cf)
{
  int i,j,k,t;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  int method=0;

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
	  for (j=0;j<nbc;j++)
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
	      cf<<Pi(t,i,j)<<" ";
	    }
	  cf<<endl;
	}
      cf<<endl;
    }

  return 1;
}

//###########################################################################################

//===========================================================================================

int Polynomial::printinfo(const Sequence & seq, ofstream& fr)
{
  int i;
  const Translator alpha = seq.ref_translator();
  fr<<"***************"<<endl;
  fr<<"*    Data     *"<<endl;
  fr<<"***************"<<endl<<endl;
  fr<<"Alphabet = {"<<alpha.int_to_str(0);
  for(i=1;i<alpha.tell_alphabet_size();i++)
    {
      fr<<","<<alpha.int_to_str(i);
    }
  fr<<"}"<<endl;
  fr<<"Sequence = "<<seq.tell_seq_name()<<endl;
  fr<<"Order    = "<<_order<<endl;
  fr<<"Degree   = "<<_nbM-1<<endl;
  fr<<endl;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  fr<<"Number of columns = "<<nbc<<endl
    <<"Number of lines   = "<<nbl<<endl
    <<"Matrix size       = "<<_tPi<<endl;
  
  int j,c; 
  double verif;
  fr<<endl;
  fr<<endl;
  fr<<"****************************************************"<<endl;
  fr<<"                   Drift of degree "<<_nbM-1<<endl;
  fr<<"****************************************************"<<endl<<endl;
  
  fr<<"Sequence length = "<<seq.tell_length()<<endl; 
  for(c=0;c<_nbM;c++)
    {
      fr<<endl<<"Transition matrix Pi_"<<c<<"/"<<_nbM-1<<endl; 
      fr<<"------------------------"<<endl;
      for(i=0;i<nbl;i++)
	{
	  verif=0;
	  for(j=0;j<nbc;j++)
	    {
	      fr<<_TM[c][i][j]<<" "; 
	      verif+=_TM[c][i][j];
	    }  
	  //fr<< "Total = "<<verif<<endl;
	  fr<<endl;
	}
    }
  for(i=0;i<_nbM;i++)
    { 
      fr<<endl<<"Coefficients of Pi_"<<i<<"/"<<_nbM-1<<endl; 
      fr<<"----------------------"<<endl;
      for(j=0;j<_nbM;j++)
	{
	  fr<<_A[i][j]<<" ";
	}
      fr<<endl;
    }
//   fr<<endl<<"Expectation"<<endl;
//   fr<<"==========="<<endl;
//   for(c=0;c<_nbM;c++)
//     {
//       fr<<"Matrix Pi_"<<c<<endl;
//       fr<<"-----------"<<endl;
//       for(i=0;i<nbl;i++)
// 	{
// 	  for(j=0;j<nbc;j++)
// 	    {	  
// 	      fr<<_E[c][i][j]<<" ";
// 	    }
// 	  fr<<endl;
// 	}
//       fr<<endl;
//     }
//   fr<<endl<<"Variance"<<endl;
//   fr<<"========"<<endl;
//   for(c=0;c<_nbM;c++)
//     {
//       fr<<"Matrix Pi_"<<c<<endl;
//       fr<<"-----------"<<endl;
//       for(i=0;i<nbl;i++)
// 	{
// 	  for(j=0;j<nbc;j++)
// 	    {	  
// 	      fr<<_V[c][i][j]<<" ";
// 	    }
// 	  fr<<endl;
// 	}
//       fr<<endl;
//     } 
  return 1;
}

//===========================================================================================


int Polynomial::printinfo(const Translator & alpha, ofstream& fr)
{
  int i;
  fr<<"***************"<<endl;
  fr<<"*    Data     *"<<endl;
  fr<<"***************"<<endl<<endl;
  fr<<"Alphabet = {"<<alpha.int_to_str(0);
  for(i=1;i<alpha.tell_alphabet_size();i++)
    {
      fr<<","<<alpha.int_to_str(i);
    }
  fr<<"}"<<endl;
  fr<<"Order  = "<<_order<<endl;
  fr<<"Degree = "<<_nbM-1<<endl;
  fr<<endl;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  fr<<"Number of columns = "<<nbc<<endl
    <<"Number of lines   = "<<nbl<<endl
    <<"Matrix size       = "<<_tPi<<endl;
  
  int j,c; 
  double verif;
  fr<<endl;
  fr<<endl;
  fr<<"****************************************************"<<endl;
  fr<<"                   Drift of degree "<<_nbM-1<<endl;
  fr<<"****************************************************"<<endl<<endl;
  
  fr<<"Sequence length = "<<_n<<endl; 
  for(c=0;c<_nbM;c++)
    {
       fr<<endl<<"Transition matrix Pi_"<<c<<"/"<<_nbM-1<<endl; 
      fr<<"------------------------"<<endl;
      for(i=0;i<nbl;i++)
	{
	  verif=0;
	  for(j=0;j<nbc;j++)
	    {
	      fr<<_TM[c][i][j]<<" "; 
	      verif+=_TM[c][i][j];
	    }  
	  //fr<< "Total = "<<verif<<endl;
	  fr<<endl;
	}
    }
  for(i=0;i<_nbM;i++)
    { 
      fr<<endl<<"Coefficients of Pi_"<<i<<"/"<<_nbM-1<<endl; 
      fr<<"----------------------"<<endl;
      for(j=0;j<_nbM;j++)
	{
	  fr<<_A[i][j]<<" ";
	}
      fr<<endl;
    }
//   fr<<endl<<"Esperance"<<endl;
//   fr<<"========="<<endl;
//   for(c=0;c<_nbM;c++)
//     {
//       fr<<"Matrix Pi_"<<c<<endl;
//       fr<<"-----------"<<endl;
//       for(i=0;i<nbl;i++)
// 	{
// 	  for(j=0;j<nbc;j++)
// 	    {	  
// 	      fr<<_E[c][i][j]<<" ";
// 	    }
// 	  fr<<endl;
// 	}
//       fr<<endl;
//     }
//   fr<<endl<<"Variance"<<endl;
//   fr<<"========"<<endl;
//   for(c=0;c<_nbM;c++)
//     {
//       fr<<"Matrix Pi_"<<c<<endl;
//       fr<<"-----------"<<endl;
//       for(i=0;i<nbl;i++)
// 	{
// 	  for(j=0;j<nbc;j++)
// 	    {	  
// 	      fr<<_V[c][i][j]<<" ";
// 	    }
// 	  fr<<endl;
// 	}
//       fr<<endl;
//     } 
  return 1;
}

//====================================================================================

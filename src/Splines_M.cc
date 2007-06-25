#include "Splines_M.h"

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

Splines_M::Splines_M (const Sequence & seq, int degree, int N)
  : Drifting_Markov(seq)
{
  //Initialization of private members
  _degree=degree; 
  _N=N;
  int d= degree;
  int nbM= _degree+1;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  int i,j,k,c,m,t,u,v;
  _K=0; 

  //Allocation of matrices table
  _TM= new double *** [_N];
  for(m=0;m<_N;m++)
    {
      _TM[m] = new double ** [nbM];
      for(c=0;c<nbM;c++)
	{
	  _TM[m][c] = new double * [nbl];
	  _TM[m][c][0]= new double [nbl*nbc];
	  for(i=1;i<nbl;i++)
	    {
	      _TM[m][c][i] = _TM[m][c][i-1]+ nbc;
	    }
	}
    }

  //Sequence cut at tab[i]
  //Warning:
  //segment 1={tab[0],tab[1]}, 
  //segment 2={tab[1]+1,tab[2]}, 
  //segment N={tab[N-1]+1,tab[N]}.
  unsigned long * tab= new unsigned long [_N+1];
  tab[0]=0;
  for(i=1;i<_N;i++)
    {
      tab[i]=(unsigned long)(i)*(unsigned long)(_n/_N)-1;
    }
  tab[_N]=_n-1;

  //==============================================================
  // Solve of systems to obtain matrices table MX=B
  //=============================================================
  // M and B allocation
 
  int dim= _N*nbM+d*(_N-1);

  double *** M = new double ** [nbl];
  for(c=0;c<nbl;c++)
    {
      M[c] = new double * [dim];
      M[c][0] = new double [dim*dim];
      for(i=1;i<dim;i++)
	{
	  M[c][i] = M[c][i-1]+dim;
	}
      for(i=0;i<dim;i++)
	{
	  for(j=0;j<dim;j++)
	    {
	      M[c][i][j]=0;
	    } 
	} 
    }
   
  double ***B = new double ** [nbl];
  for(c=0;c<nbl;c++)
    {
      B[c] = new double * [nbc];
      B[c][0]= new double [nbc*dim];
      for(i=1;i<nbc;i++)
	{
	  B[c][i] = B[c][i-1]+ dim;
	}
      for(i=0;i<nbc;i++)
	{
	  for(j=0;j<dim;j++)
	    {
	      B[c][i][j]=0;
	    }
	}
    }
 

  // Terms (sums) of M and B
  // Allocation
  // sumM[u][i][j]= \sum_{t=tab[j]}^{tab[j+1]} \one_{u}(t/n)^i
  // sumB[u][v][i][j]= \sum_{t=tab[j]}^{tab[j+1]} \one_{uv}(t/n)^i
  // cf report

  int size=2*_degree+1;

  double *** sumM= new double ** [nbl]; 
  for(u=0;u<nbl;u++)
    {
      sumM[u]= new double * [size];
      sumM[u][0]= new double [size*_N];
      for(i=1;i<size;i++)
	{
	  sumM[u][i] = sumM[u][i-1]+_N;
	}
      for(i=0;i<size;i++)
	{
	  for(j=0;j<N;j++)
	    {
	      sumM[u][i][j] = 0;

	    }
	}
    }

  double **** sumB= new double *** [nbl]; 
  for(u=0;u<nbl;u++)
    {
      sumB[u]= new double ** [nbc];
      for(v=0;v<nbc;v++)
	{
	  sumB[u][v]= new double * [size];
	  sumB[u][v][0]= new double [size*_N];
     
	  for(i=1;i<size;i++)
	    {
	      sumB[u][v][i] = sumB[u][v][i-1]+_N;
	    } 
	  for(i=0;i<size;i++)
	    {
	      for(j=0;j<N;j++)
		{
		  sumB[u][v][i][j] = 0;
		}
	    }
	}
    }

  //Initialisation of sumM and sumB
  int ud=0;
  i=1;
  for(i=1;i<_order;i++)
    {
      ud+=int(pow(double(_alphabet_size),i));
    }  
  int uf=ud+int(pow(double(_alphabet_size),i));

  int cpt;
  double td, ad, nd; 
  //Warning nd = sequence size - 1
  nd=double(_n)-1;
  double pt;

  //First segment
  for(t=_order;t<=tab[1];t++)
    { 
      td= double(t);
      for(u=ud;u<uf;u++)
	{
	  //Code of markovian past: 
	  //Example A={a,b} 
	  //Order 1: a=0, b=1; order 2: aa=2, ab=3, ba=4, bb=5; order 3:  aaa=6, etc...
	  //tell_code(t) gives code of t-order...t
	  if(u == seq.tell_code(t)/_alphabet_size-1)
	    {
	      pt=1;
	      for(j=0;j<size;j++)
		{
		  sumM[u-ud][j][0]+=pt;   
		  pt=pt*td/nd;
		}
	      
	      for(v=0;v<nbc;v++)
		{
		  //tell_code(t) gives code of t
		  if(v==seq.tell_int(t))
		    { 
		      pt=1;
		      for(j=0;j<size;j++)
			{
			  sumB[u-ud][v][j][0]+=pt;
			  pt=pt*td/nd;
			}
		    }
		}	    	     
	    }
	}
    }

  //Others segments
  for(k=1;k<_N;k++)
    {
      for(t=tab[k]+1;t<=tab[k+1];t++)
	{  
	  td= double(t);       
	  for(u=ud;u<uf;u++)
	    {
	      //Code of markovian past: 
	      //Example A={a,b} 
	      //Order 1: a=0, b=1; order 2: aa=2, ab=3, ba=4, bb=5; order 3:  aaa=6, etc...
	      //tell_code(t) gives code of t-order...t
	      if(u == seq.tell_code(t)/_alphabet_size-1)
		{
		  pt=1;
		  for(j=0;j<size;j++)
		    {
		      sumM[u-ud][j][k]+=pt;   
		      pt=pt*td/nd;
		    }

		  for(v=0;v<nbc;v++)
		    { 
		      //tell_code(t) gives code of t
		      if(v==seq.tell_int(t))
			{ 
			  pt=1;
			  for(j=0;j<size;j++)
			    {
			      sumB[u-ud][v][j][k]+=pt;
			      pt=pt*td/nd;
			    }
			}
		    }	    	     
		}
	    }
	}
    }

  //=========================================
  //   //OK
  //   if (VERBOSE)
  //     {
  //       cout<<endl<<"Tab="<<endl;
  //       for(k=0;k<_N;k++)
  // 	{
  // 	  cout<<tab[k]<<" ";
  // 	}
  //       cout<<tab[k]<<endl;

  //       cout<<endl<<"sumM="<<endl;
  //       for(u=0;u<nbl;u++)
  // 	{
  // 	  for(i=0;i<size;i++)
  // 	    {
  // 	      for(j=0;j<N;j++)
  // 		{
  // 		  cout<<sumM[u][i][j]<<" ";
  // 		}
  // 	      cout<<endl;
  // 	    }
  // 	  cout<<endl;
  // 	}

  //       cout<<endl<<"sumB="<<endl;
  //       for(u=0;u<nbl;u++)
  // 	{
  // 	  for(v=0;v<nbc;v++)
  // 	    {
  // 	      for(i=0;i<size;i++)
  // 		{
  // 		  for(j=0;j<N;j++)
  // 		    {
  // 		      cout<<sumB[u][v][i][j]<<" ";
  // 		    }
  // 		  cout<<endl;
  // 		}
  // 	      cout<<endl;
  // 	    }
  // 	  cout<<endl;
  // 	}
  //     }
  //========================================

  //Table of power of tab[i]

  //alpha[i][j]= (tab[j])^i/n^i
  double ** alpha = new double * [nbM];
  alpha[0]= new double [nbM*(_N+1)];
  for(i=1;i<nbM;i++)
    {
      alpha[i] = alpha[i-1]+(_N+1);
    }
  for(j=0;j<_N+1;j++)
    {  
      alpha[0][j]=1;
      for(i=1;i<nbM;i++)
	{
	  alpha[i][j]=alpha[i-1][j]*tab[j]/nd;
	}
    }

  //========================================
  
  //Initialisation of M and B
  //======M=======
  for (c=0;c<nbl;c++)
    {	 
      //Sigma_1
      for(i=0;i<N;i++)
	{
	  for(j=0;j<d+1;j++)
	    {
	      for(k=0;k<d+1;k++)
		{
		  M[c][i*(d+1)+k][i*(d+1)+j]= sumM[c][k+j][i];
		}
	    }
	}
      //Sigma_2
      int s1=N*(d+1);
      for(i=0;i<N-1;i++)
	{
	  for(j=0;j<d;j++)
	    {
	      for(k=j;k<d+1;k++)
		{
		  M[c][s1+i*d+j][i*(d+1)+k] = 
		    (factorielle(k)/factorielle(k-j))*alpha[k-j][i+1] ;
		}
	      for(k=d+1+j;k<2*(d+1);k++)
		{
		  M[c][s1+i*d+j][i*(d+1)+k]= 
		    -(factorielle(k-(d+1))/factorielle(k-(d+1+j)))*alpha[k-(d+1+j)][i+1] ;
		}
	    }
	}
      //Sigma_3
      for(i=0;i<N-1;i++)
	{
	  for(j=0;j<d;j++)
	    {
	      for(k=j;k<d+1;k++)
		{
		  M[c][i*(d+1)+k][s1+i*d+j] = 
		    (factorielle(k)/factorielle(k-j))*alpha[k-j][i+1] ;
		}
	      for(k=d+1+j;k<2*(d+1);k++)
		{
		  M[c][i*(d+1)+k][s1+i*d+j]= 
		    -(factorielle(k-(d+1))/factorielle(k-(d+1+j)))*alpha[k-(d+1+j)][i+1] ;
		}
	    }
	}

    }

  //=======B=======

  for (c=0;c<nbl;c++)
    {	 
      for(j=0;j<nbc;j++)
	{
	  for(i=0;i<N;i++)
	    {
	      for(k=0;k<d+1;k++)
		{
		  B[c][j][i*(d+1)+k]= sumB[c][j][k][i];
		}
	    }
	}
    }

  //=============================

  //   //The System
  //   //OK
  //    if(VERBOSE)
  //      {
  //        cout<<endl<<"M="<<endl;
  //        for(c=0;c<nbl;c++)
  //  	{ 
  //  	  for(i=0;i<dim;i++)
  //  	    {
  //  	      for(j=0;j<dim;j++)
  //  		{
  //  		  cout<<M[c][i][j]<<" ";;
  //  		} 
  //  	      cout<<endl;
  //  	    } 
  //  	  cout<<endl;
  //  	}
   
  //        cout<<endl<<"B="<<endl;
  //        for(c=0;c<nbl;c++)
  //  	{
  //  	  for(i=0;i<nbc;i++)
  //  	    {
  //  	      for(j=0;j<dim;j++)
  //  		{
  //  		  cout<<B[c][i][j]<<" ";
  //  		}
  //  	      cout<<endl;
  //  	    }
  //  	  cout<<endl;
  //  	}
  //      }
 

  //=====================================

  //Solve the system
  
  int NN=dim, nrhs=nbc, lda=dim, ldb=dim, info;
  int * ipiv = new int[NN];
  for(c=0;c<nbl;c++)
    {
      dgesv_( NN, nrhs, M[c][0], lda, ipiv, B[c][0], ldb, info );
    }
  delete[] ipiv;  

  //Solution of the system  
  
  for(m=0;m<_N;m++)
    {
      for(c=0;c<nbM;c++)
	{
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<nbc;j++)
		{
		  _TM[m][c][i][j]=B[i][j][nbM*m+c];
		}
	    }
	}
    }

  double verif;

  //   //TEST POUR VOIR LES LAMBDAS:   
  //   if(VERBOSE)
  //     {
  //       cout<<endl<<"Lambda="<<endl;
	  
  //       for(k=nbM*m;k<dim;k++)
  // 	{
  // 	  for(i=0;i<nbl;i++)
  // 	    {
  // 	      verif=0;
  // 	      for(j=0;j<nbc;j++)
  // 		{
  // 		  cout<<B[i][j][k]<<" ";
  // 		  verif+=B[i][j][k];		  
  // 		}	
  // 	      cout<<" Total ="<<verif; 
  // 	      cout<<endl;
  // 	    }  
  // 	  cout<<endl;
  // 	}
  //       cout<<endl;
  //     }
  //   //--------------------------

  if(VERBOSE)
    {
      cout<<endl<<"TM="<<endl;
      for(m=0;m<_N;m++)
	{
	  for(c=0;c<nbM;c++)
	    {
	      for(i=0;i<nbl;i++)
		{
		  verif=0;
		  for(j=0;j<nbc;j++)
		    {
		      cout<<_TM[m][c][i][j]<<" ";
		      verif+=_TM[m][c][i][j];
		    }
		  cout<<" Total ="<<verif; 
		  cout<<endl;
		}
	      cout<<endl;
	    }
	  cout<<endl;
	}
    }


  //free 
 
  delete[] tab;

  for(u=0;u<nbl;u++)
    {
      delete[] sumM[u][0];
      delete[] sumM[u];
      for(v=0;v<nbc;v++)
	{
	  delete[] sumB[u][v][0];
	  delete[] sumB[u][v];
	}
      delete[] sumB[u];
    }
  delete[] sumM;
  delete[] sumB;
  delete[] alpha[0];
  delete[] alpha;

  for(c=0;c<nbl;c++)
    {    
      delete[] M[c][0];
      delete[] M[c];
      delete[] B[c][0];
      delete[] B[c];
    }
  delete[] M;
  delete[] B;
    
}


//###################################################################################

//Mean Pi_t

// Memory allocation and initialization of private members except:
// 1) Matrices table _TM
// 2) Coefficients table
// ie Pi_t!!! 

Splines_M::Splines_M (const SequenceSet & seqset, int degree, int N)
  : Drifting_Markov(seqset)
{
  int i,j,c,m,u,v,t,k;
  
  //Initialization of private members

  _N=N;
  _degree=degree; 
  int nbM=_degree+1;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));

  _K=0; 

  //Warning nd = sequence size - 1
  double nd=double(_n)-1;

  //Allocation of matrices table: mean of  Pi_t
  _TM= new double *** [_N];
  for(m=0;m<_N;m++)
    {
      _TM[m] = new double ** [nbM];
      for(c=0;c<nbM;c++)
	{
	  _TM[m][c] = new double * [nbl];
	  _TM[m][c][0]= new double [nbl*nbc];
	  for(i=1;i<nbl;i++)
	    {
	      _TM[m][c][i] = _TM[m][c][i-1]+ nbc;
	    }
	}
    }

  //_TM=0
  for(m=0;m<_N;m++)
    {
      for(c=0; c<nbM; c++)
	{  
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<nbc;j++)
		{
		  _TM[m][c][i][j]=0;
		}
	    }
	}
    }

  //Allocation of matrices table: Pi_t for one sequence
  double **** TM= new double *** [_N];
  for(m=0;m<_N;m++)
    {
      TM[m] = new double ** [nbM];
      for(c=0;c<nbM;c++)
	{
	  TM[m][c] = new double * [nbl];
	  TM[m][c][0]= new double [nbl*nbc];
	  for(i=1;i<nbl;i++)
	    {
	      TM[m][c][i] = TM[m][c][i-1]+ nbc;
	    }
	}
    }

  //Sequence cut at tab[i]
  //Warning:
  //segment 1={tab[0],tab[1]}, 
  //segment 2={tab[1]+1,tab[2]}, 
  //segment N={tab[N-1]+1,tab[N]}.
  unsigned long * tab= new unsigned long [_N+1];
  tab[0]=0;
  for(i=1;i<_N;i++)
    {
      tab[i]=(unsigned long)(i)*(unsigned long)(_n/_N)-1;
    }
  tab[_N]=_n-1;

  //Table of power of tab[i]
  //alpha[i][j]= (tab[j])^i/n^i
  double ** alpha = new double * [nbM];
  alpha[0]= new double [nbM*(_N+1)];
  for(i=1;i<nbM;i++)
    {
      alpha[i] = alpha[i-1]+(_N+1);
    }
  for(j=0;j<_N+1;j++)
    {  
      alpha[0][j]=1;
      for(i=1;i<nbM;i++)
	{
	  alpha[i][j]=alpha[i-1][j]*tab[j]/nd;
	}
    }

  int ns;
  int nbs=seqset.tell_nb_sequence(); 
  int d = _degree;
   
  int dim= _N*nbM+d*(_N-1);;  
  int size=2*_degree+1;
  //Allocation of M and B and sumM and sumB
  double *** M = new double ** [nbl];
  for(c=0;c<nbl;c++)
    {
      M[c] = new double * [dim];
      M[c][0] = new double [dim*dim];
      for(i=1;i<dim;i++)
	{
	  M[c][i] = M[c][i-1]+dim;
	}
    }
  double ***B = new double ** [nbl];
  for(c=0;c<nbl;c++)
    {
      B[c] = new double * [nbc];
      B[c][0]= new double [nbc*dim];
      for(i=1;i<nbc;i++)
	{
	  B[c][i] = B[c][i-1]+ dim;
	}
    }

  double *** sumM= new double ** [nbl]; 
  for(u=0;u<nbl;u++)
    {
      sumM[u]= new double * [size];
      sumM[u][0]= new double [size*_N];
      for(i=1;i<size;i++)
	{
	  sumM[u][i] = sumM[u][i-1]+_N;
	}
    }
      
  double **** sumB= new double *** [nbl]; 
  for(u=0;u<nbl;u++)
    {
      sumB[u]= new double ** [nbc];
      for(v=0;v<nbc;v++)
	{
	  sumB[u][v]= new double * [size];
	  sumB[u][v][0]= new double [size*_N];     
	  for(i=1;i<size;i++)
	    {
	      sumB[u][v][i] = sumB[u][v][i-1]+_N;
	    } 
	}
    }

  for(ns=0;ns<nbs;ns++)
    { 
      if(VERBOSE)
	{
	  cout<<endl;
	  cout<<"================"<<endl;
	  cout<<" Sequence "<<ns<<endl; 
	  cout<<"================"<<endl;

	}

      //==============================================================
      // Solve of systems to obtain matrices table MX=B
      //=============================================================
      // M and B and sumM and sumB to zero!
 
      for(c=0;c<nbl;c++)
	{
	  for(i=0;i<dim;i++)
	    {
	      for(j=0;j<dim;j++)
		{
		  M[c][i][j]=0;
		} 
	    } 
	  for(i=0;i<nbc;i++)
	    {
	      for(j=0;j<dim;j++)
		{
		  B[c][i][j]=0;
		}
	    }
	  for(i=0;i<size;i++)
	    {
	      for(j=0;j<N;j++)
		{
		  sumM[c][i][j] = 0;
		}
	    }
	  for(v=0;v<nbc;v++)
	    { 
	      for(i=0;i<size;i++)
		{
		  for(j=0;j<N;j++)
		    {
		      sumB[c][v][i][j] = 0;
		    }
		}
	    }
	}
 
      // Terms (sums) of M and B
      // Allocation
      // sumM[u][i][j]= \sum_{t=tab[j]}^{tab[j+1]} \one_{u}(t/n)^i
      // sumB[u][v][i][j]= \sum_{t=tab[j]}^{tab[j+1]} \one_{uv}(t/n)^i
      // cf report
 
      //Initialisation of sumM and sumB
      int ud=0;
      i=1;
      for(i=1;i<_order;i++)
	{
	  ud+=int(pow(double(_alphabet_size),i));
	}  
      int uf=ud+int(pow(double(_alphabet_size),i));

      int cpt;
      double td, ad, nd; 
      //Warning nd = sequence size - 1
      nd=double(_n)-1;
      double pt;

      //First segment
      for(t=_order;t<=tab[1];t++)
	{ 
	  td= double(t);
	  for(u=ud;u<uf;u++)
	    {
	      //Code of markovian past: 
	      //Example A={a,b} 
	      //Order 1: a=0, b=1; order 2: aa=2, ab=3, ba=4, bb=5; order 3:  aaa=6, etc...
	      //tell_code(t) gives code of t-order...t
	      if(u == seqset(ns).tell_code(t)/_alphabet_size-1)
		{
		  pt=1;
		  for(j=0;j<size;j++)
		    {
		      sumM[u-ud][j][0]+=pt;   
		      pt=pt*td/nd;
		    }
	      
		  for(v=0;v<nbc;v++)
		    {
		      //tell_code(t) gives code of t
		      if(v==seqset(ns).tell_int(t))
			{ 
			  pt=1;
			  for(j=0;j<size;j++)
			    {
			      sumB[u-ud][v][j][0]+=pt;
			      pt=pt*td/nd;
			    }
			}
		    }	    	     
		}
	    }
	}

      //Others segments
      for(k=1;k<_N;k++)
	{
	  for(t=tab[k]+1;t<=tab[k+1];t++)
	    {  
	      td= double(t); 
	      for(u=ud;u<uf;u++)
		{
		  //Code of markovian past: 
		  //Example A={a,b} 
		  //Order 1: a=0, b=1; order 2: aa=2, ab=3, ba=4, bb=5; order 3:  aaa=6, etc...
		  //tell_code(t) gives code of t-order...t
		  if(u == seqset(ns).tell_code(t)/_alphabet_size-1)
		    {
		      pt=1;
		      for(j=0;j<size;j++)
			{
			  sumM[u-ud][j][k]+=pt;   
			  pt=pt*td/nd;
			}

		      for(v=0;v<nbc;v++)
			{ 
			  //tell_code(t) gives code of t
			  if(v==seqset(ns).tell_int(t))
			    { 
			      pt=1;
			      for(j=0;j<size;j++)
				{
				  sumB[u-ud][v][j][k]+=pt;
				  pt=pt*td/nd;
				}
			    }
			}	    	     
		    }
		}
	    }
	}

      //=========================================
      //       //OK      
      //       if (VERBOSE)
      // 	{
      // 	  cout<<endl<<"Tab="<<endl;
      // 	  for(k=0;k<_N;k++)
      // 	    {
      // 	      cout<<tab[k]<<" ";
      // 	    }
      // 	  cout<<tab[k]<<endl;

      // 	  cout<<endl<<"sumM="<<endl;
      // 	  for(u=0;u<nbl;u++)
      // 	    {
      // 	      for(i=0;i<size;i++)
      // 		{
      // 		  for(j=0;j<N;j++)
      // 		    {
      // 		      cout<<sumM[u][i][j]<<" ";
      // 		    }
      // 		  cout<<endl;
      // 		}
      // 	      cout<<endl;
      // 	    }

      // 	  cout<<endl<<"sumB="<<endl;
      // 	  for(u=0;u<nbl;u++)
      // 	    {
      // 	      for(v=0;v<nbc;v++)
      // 		{
      // 		  for(i=0;i<size;i++)
      // 		    {
      // 		      for(j=0;j<N;j++)
      // 			{
      // 			  cout<<sumB[u][v][i][j]<<" ";
      // 			}
      // 		      cout<<endl;
      // 		    }
      // 		  cout<<endl;
      // 		}
      // 	      cout<<endl;
      // 	    }
      // 	}


      //ICI
      //========================================
  
      //Initialisation of M and B 
      //======M=======
      for (c=0;c<nbl;c++)
	{	 
	  //Sigma_1
	  for(i=0;i<N;i++)
	    {
	      for(j=0;j<d+1;j++)
		{
		  for(k=0;k<d+1;k++)
		    {
		      M[c][i*(d+1)+k][i*(d+1)+j]= sumM[c][k+j][i];
		    }
		}
	    }
	  //Sigma_2
	  int s1=N*(d+1);
	  for(i=0;i<N-1;i++)
	    {
	      for(j=0;j<d;j++)
		{
		  for(k=j;k<d+1;k++)
		    {
		      M[c][s1+i*d+j][i*(d+1)+k] = 
			(factorielle(k)/factorielle(k-j))*alpha[k-j][i+1] ;
		    }
		  for(k=d+1+j;k<2*(d+1);k++)
		    {
		      M[c][s1+i*d+j][i*(d+1)+k]= 
			-(factorielle(k-(d+1))/factorielle(k-(d+1+j)))*alpha[k-(d+1+j)][i+1] ;
		    }
		}
	    }
	  //Sigma_3
	  for(i=0;i<N-1;i++)
	    {
	      for(j=0;j<d;j++)
		{
		  for(k=j;k<d+1;k++)
		    {
		      M[c][i*(d+1)+k][s1+i*d+j] = 
			(factorielle(k)/factorielle(k-j))*alpha[k-j][i+1] ;
		    }
		  for(k=d+1+j;k<2*(d+1);k++)
		    {
		      M[c][i*(d+1)+k][s1+i*d+j]= 
			-(factorielle(k-(d+1))/factorielle(k-(d+1+j)))*alpha[k-(d+1+j)][i+1] ;
		    }
		}
	    }

	}

      //=======B=======

      for (c=0;c<nbl;c++)
	{	 
	  for(j=0;j<nbc;j++)
	    {
	      for(i=0;i<N;i++)
		{
		  for(k=0;k<d+1;k++)
		    {
		      B[c][j][i*(d+1)+k]= sumB[c][j][k][i];
		    }
		}
	    }
	}

      //=============================

      //=============================

      //       //OK
      //       //The System
      //       if(VERBOSE)
      // 	{
      // 	  cout<<endl<<"M="<<endl;
      // 	  for(c=0;c<nbl;c++)
      // 	    { 
      // 	      for(i=0;i<dim;i++)
      // 		{
      // 		  for(j=0;j<dim;j++)
      // 		    {
      // 		      cout<<M[c][i][j]<<" ";;
      // 		    } 
      // 		  cout<<endl;
      // 		} 
      // 	      cout<<endl;
      // 	    }
       
      // 	  cout<<endl<<"B="<<endl;
      // 	  for(c=0;c<nbl;c++)
      // 	    {
      // 	      for(i=0;i<nbc;i++)
      // 		{
      // 		  for(j=0;j<dim;j++)
      // 		    {
      // 		      cout<<B[c][i][j]<<" ";
      // 		    }
      // 		  cout<<endl;
      // 		}
      // 	      cout<<endl;
      // 	    }
      // 	}
 

      //=====================================

      //Solve the system
  
      int NN=dim, nrhs=nbc, lda=dim, ldb=dim, info;
      int * ipiv = new int[NN];
      for(c=0;c<nbl;c++)
	{
	  dgesv_( NN, nrhs, M[c][0], lda, ipiv, B[c][0], ldb, info );
	}
      //Solution of the system 
      for(m=0;m<_N;m++)
	{
	  for(c=0;c<nbM;c++)
	    {
	      for(i=0;i<nbl;i++)
		{
		  for(j=0;j<nbc;j++)
		    {
		      TM[m][c][i][j]=B[i][j][nbM*m+c];
		    }
		}
	    }
	}

      double verif; 
      //       if(VERBOSE)
      // 	{
      // 	  cout<<endl<<"TM="<<endl;
      // 	  for(m=0;m<_N;m++)
      // 	    {
      // 	      for(c=0;c<nbM;c++)
      // 		{
      // 		  for(i=0;i<nbl;i++)
      // 		    {
      // 		      verif=0;
      // 		      for(j=0;j<nbc;j++)
      // 			{
      // 			  cout<<TM[m][c][i][j]<<" ";
      // 			  verif+=TM[m][c][i][j];
      // 			}
      // 		      cout<<" Total ="<<verif; 
      // 		      cout<<endl;
      // 		    }
      // 		  cout<<endl;
      // 		}
      // 	      cout<<endl;
      // 	    }
      // 	}
      delete[] ipiv;

      //Add TM in _TM 
      for(m=0;m<_N;m++)
	{
	  for(c=0; c<nbM; c++)
	    {  
	      for(i=0;i<nbl;i++)
		{
		  for(j=0;j<nbc;j++)
		    {
		      _TM[m][c][i][j]+= TM[m][c][i][j];
		    }
		}
	    }
	}
    }

  //Divide _TM by the number of sequences
  for(m=0;m<_N;m++)
    {
      for(c=0; c<nbM; c++)
	{  
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<nbc;j++)
		{
		  _TM[m][c][i][j]=_TM[m][c][i][j]/double(nbs) ;
		}
	    }
	}
    }

  double verif;
  if(VERBOSE)
    {
      cout<<endl<<"_TM="<<endl;
      for(m=0;m<_N;m++)
	{
	  for(c=0;c<nbM;c++)
	    {
	      for(i=0;i<nbl;i++)
		{
		  verif=0;
		  for(j=0;j<nbc;j++)
		    {
		      cout<<_TM[m][c][i][j]<<" ";
		      verif+=_TM[m][c][i][j];
		    }
		  cout<<" Total ="<<verif; 
		  cout<<endl;
		}
	      cout<<endl;
	    }
	  cout<<endl;
	}
    }

  //free 
 
  delete[] tab;

  for(u=0;u<nbl;u++)
    {
      delete[] sumM[u][0];
      delete[] sumM[u];
      for(v=0;v<nbc;v++)
	{
	  delete[] sumB[u][v][0];
	  delete[] sumB[u][v];
	}
      delete[] sumB[u];
    }
  delete[] sumM;
  delete[] sumB;
  delete[] alpha[0];
  delete[] alpha;

  for(m=0;m<_N;m++)
    {
      for(c=0;c<nbM;c++)
	{
	  delete[] TM[m][c][0];
	  delete[] TM[m][c];
	}
      delete[] TM[m];      
    }
  delete[] TM;
     
  for(c=0;c<nbl;c++)
    {    
      delete[] M[c][0];
      delete[] M[c];
      delete[] B[c][0];
      delete[] B[c];
    }
  delete[] M;
  delete[] B;



}

//====================================================================================
//====================================================================================

Splines_M::Splines_M(char * config_file)
{
  ifstream cf(config_file);
  int method;
  //method = 1
  cf>>method;
  cf>>_alphabet_size;
  cf>>_n;
  cf>>_order;
  cf>>_degree;
  cf>>_N;

  int nbM=_degree+1;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));

  _tPi=_alphabet_size * int(pow(double(_alphabet_size),_order));
  _K=0; 

  int c,i,j,m;
  int k,lo,ha; 
  int d = nbM-1;
     

  //Allocation of matrices table
  _TM= new double *** [_N];
  for(m=0;m<_N;m++)
    {
      _TM[m] = new double ** [nbM];
      for(c=0;c<nbM;c++)
	{
	  _TM[m][c] = new double * [nbl];
	  _TM[m][c][0]= new double [nbl*nbc];
	  for(i=1;i<nbl;i++)
	    {
	      _TM[m][c][i] = _TM[m][c][i-1]+ nbc;
	    }
	}
    }

  //Reading of TM
  for(m=0;m<_N;m++)
    {
      for(k=0;k<nbM;k++)
	{
	  for (i=0; i<nbl;i++)
	    {
	      for (j=0;j<nbc;j++)
		{
		  cf>>_TM[m][k][i][j];
		}	  
	    }
	}
    }
  cf.close();
}


//====================================================================================
//====================================================================================


Splines_M::Splines_M(Splines_M & C) : Drifting_Markov(C)
{
  int c,i,j,m;

  _degree = C._degree;
  _K=C._K; 
  _N=C._N;

  int nbM=_degree+1;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order)); 


  //Allocation of matrices table
  _TM= new double *** [_N];
  for(m=0;m<_N;m++)
    {
      _TM[m] = new double ** [nbM];
      for(c=0;c<nbM;c++)
	{
	  _TM[m][c] = new double * [nbl];
	  _TM[m][c][0]= new double [nbl*nbc];
	  for(i=1;i<nbl;i++)
	    {
	      _TM[m][c][i] = _TM[m][c][i-1]+ nbc;
	    }
	}
    }

  //Copy  
  for(m=0;m<_N;m++)
    {
      for(c=0; c<nbM; c++)
	{  
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<nbc;j++)
		{
		  _TM[m][c][i][j] = C._TM[m][c][i][j];
		}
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

//Splines_M::~Splines_M(){}
Splines_M::~Splines_M()
{
  int c,m;
  int nbM=_degree+1;
  for(m=0;m<_N;m++)
    {
      for (c=0;c<nbM;c++)
	{
	  delete[] _TM[m][c][0];
	  delete[] _TM[m][c];
	}
      delete[] _TM[m]; 
    }
  delete[] _TM;
}


//###########################################################################################
//Number of parameters
int Splines_M::nb_param()
{
  return _K;
}

//###########################################################################################


//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
 
//Quadratic distance between this._TM and C._TM
int Splines_M::mean_distance(Splines_M & C)
{
  //No comparaisons if not the same order
  if((_tPi!=C._tPi)||(_degree!=C._degree))
    { 
      cout<<"==============================================================="<<endl;
      cout<<"                         mean_distance                         "<<endl;
      cout<<"                                                               "<<endl;
      cout<<"          Error : Not the same order, not comparable           "<<endl;
      cout<<"==============================================================="<<endl;
      return -1;
    }
  
  int c,i,j,m;
  double D1=0, D2=0; 
  int nbM=_degree+1;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  for(m=0;m<_N;m++)
    {  
      for(c=0;c<nbM;c++)
	{
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<nbc;j++)
		{
		  D1+=abs(_TM[m][c][i][j]-C._TM[m][c][i][j]);
		  D2+=pow(_TM[m][c][i][j]-C._TM[m][c][i][j],double(2));
		}
	    }
	}
    }
  double ne = double(_N*nbM*nbl*nbc);
  cout<<"   Sum             = "<<D1<<endl;
  cout<<"   Mean            = "<<D1/ne<<endl;
  cout<<"   Sum of squares  = "<<D2<<endl;
  cout<<"   Mean of squares = "<<D2/ne<<endl;
}
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


//###########################################################################################

//Pi[code] at position t 
//Begin at 0 and end at _tPi-1

double Splines_M::Pi(int t, int code)
{
  double Pi_t;
  int c,i,j,m;
  int nbM=_degree+1;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));

  //Sequence cut at tab[i]
  //Warning:
  //segment 1={tab[0],tab[1]}, 
  //segment 2={tab[1]+1,tab[2]}, 
  //segment N={tab[N-1]+1,tab[N]}.
  unsigned long * tab= new unsigned long [_N+1];
  tab[0]=0;
  for(m=1;m<_N;m++)
    {
      tab[m]=(unsigned long)(m)*(unsigned long)(_n/_N)-1;
    }
  tab[_N]=_n-1;

  //Warning: we divide by sequence size - 1
  //Warning convert double to int...
  double k;
  int nseg=t/(_n/_N);
  if(nseg==_N)
    {
      nseg=nseg-1;
    }
  if(_n%2==1)
    {
      k=double(t)/double(_n-1);
    }
  else
    {      
      k=double(t)/double(_n);
    }
  if ((code>_tPi)||(k>1))
    {
      cout<<"Error: code not correct or t not correct"<<endl;
      delete[] tab;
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
	  for(c=0;c<nbM;c++)
	    {
	      vect[j]+=_TM[nseg][c][code/nbc][j]*pow(k,double(c));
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

      delete[] tab;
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

double Splines_M::Pi(int t, int i, int j)
{
    double Pi_t;
  int c,l,m;
  int nbM=_degree+1;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));

  //Sequence cut at tab[i]
  //Warning:
  //segment 1={tab[0],tab[1]}, 
  //segment 2={tab[1]+1,tab[2]}, 
  //segment N={tab[N-1]+1,tab[N]}.
  unsigned long * tab= new unsigned long [_N+1];
  tab[0]=0;
  for(m=1;m<_N;m++)
    {
      tab[m]=(unsigned long)(m)*(unsigned long)(_n/_N)-1;
    }
  tab[_N]=_n-1;

  //Warning: we divide by sequence size - 1
  //Warning convert double to int...
  double k;
  int nseg=t/(_n/_N);
  if(nseg==_N)
    {
      nseg=nseg-1;
    }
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
      delete[] tab;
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
	  for(c=0;c<nbM;c++)
	    {
	      vect[l]+=_TM[nseg][c][i][l]*pow(k,double(c));
	    }	  
  	  //Normalization
  	  //vect[l]=abs(vect[l]);
  	  //sum+=vect[l];
	}
      for(l=0;l<nbc;l++)
    	{
    	  //vect[l]=vect[l]/sum;
    	}
      Pi_t=vect[j];  

      delete[] tab;
      delete[] vect;
      return Pi_t;
    }
}


//###########################################################################################

//Degree
int Splines_M::degree()
{
  return _degree;
}

//===========================================================================================

int Splines_M::config_file(ofstream& cf)
{
  int c,i,j,k,m,t;
  int nbM=_degree+1;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  int method=1;

  cf<<method<<endl;
  cf<<_alphabet_size<<endl;
  cf<<_n<<endl;
  cf<<_order<<endl;
  cf<<_degree<<endl;
  cf<<_N<<endl;
  cf<<endl;

  for(m=0;m<_N;m++)
    {
      for(c=0;c<nbM;c++)
	{
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<nbc;j++)
		{
		  cf<<_TM[m][c][i][j]<<" ";
		}
	      cf<<endl;
	    }
	  cf<<endl;
	}
      cf<<endl;
    }
  return 1;
}

//###########################################################################################

//===========================================================================================

int Splines_M::printinfo(const Sequence & seq, ofstream& fr)
{
  int i;  
  int nbM=_degree+1;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));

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
  fr<<"Sequence           = "<<seq.tell_seq_name()<<endl;
  fr<<"Order              = "<<_order<<endl;
  fr<<"Degree             = "<<nbM-1<<endl;
  fr<<"Number of segments = "<<_N<<endl;
  fr<<endl;
  fr<<"Number of columns  = "<<nbc<<endl
    <<"Number of lines    = "<<nbl<<endl
    <<"Matrix size        = "<<_tPi<<endl;
  
  int j,c,m; 
  double verif;
  fr<<endl;
  fr<<endl;
  fr<<"****************************************************"<<endl;
  fr<<"                   Drift of degree "<<nbM-1<<endl;
  fr<<"****************************************************"<<endl<<endl;
  
  fr<<"Sequence length = "<<seq.tell_length()<<endl; 

  for(m=0;m<_N;m++)
    {
      fr<<endl<<"Segment "<<m<<endl; 
      fr<<"=========="<<endl;
      for(c=0;c<nbM;c++)
	{ 
	  fr<<endl<<"Matrix M_"<<c<<endl; 
	  fr<<"-----------"<<endl;
	  for(i=0;i<nbl;i++)
	    {
	      verif=0;
	      for(j=0;j<nbc;j++)
		{
		  fr<<_TM[m][c][i][j]<<" "; 
		  verif+=_TM[m][c][i][j];
		}
	      //fr<< "Total = "<<verif<<endl;
	      fr<<endl;
	    }
	  fr<<endl;
	}
      fr<<endl;
    }
  return 1;
}

//===========================================================================================


int Splines_M::printinfo(const Translator & alpha, ofstream& fr)
{
  int i;  
  int nbM=_degree+1;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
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
  fr<<"Degree = "<<nbM-1<<endl; 
  fr<<"Number of segments = "<<_N<<endl;
  fr<<endl;
  fr<<"Number of columns = "<<nbc<<endl
    <<"Number of lines   = "<<nbl<<endl
    <<"Matrix size       = "<<_tPi<<endl;
  
  int j,c,m; 
  double verif;
  fr<<endl;
  fr<<endl;
  fr<<"****************************************************"<<endl;
  fr<<"                   Drift of degree "<<nbM-1<<endl;
  fr<<"****************************************************"<<endl<<endl;
  
  fr<<"Sequence length = "<<_n<<endl; 

  for(m=0;m<_N;m++)
    {
      fr<<endl<<"Segment "<<m<<endl; 
      fr<<"=========="<<endl;
      for(c=0;c<nbM;c++)
	{ 
	  fr<<endl<<"Matrix M_"<<c<<endl; 
	  fr<<"-----------"<<endl;
	  for(i=0;i<nbl;i++)
	    {
	      verif=0;
	      for(j=0;j<nbc;j++)
		{
		  fr<<_TM[m][c][i][j]<<" "; 
		  verif+=_TM[m][c][i][j];
		}
	      //fr<< "Total = "<<verif<<endl;
	      fr<<endl;
	    }
	  fr<<endl;
	}
      fr<<endl;
    }
  return 1;
}

//====================================================================================

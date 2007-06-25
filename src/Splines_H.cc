#include "Splines_H.h"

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

Splines_H::Splines_H
(const Sequence & seq, int N)
: Drifting_Markov(seq)
{
  //Initialization of private members
  _degree=3; 
  _N=N;
  int nbM=_degree+1;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  int i,j,k,c,m,u,v,t;
  _K=nbM*nbl*(nbc-1)*2*_N; 

  int nbp=nbM+2;
  int dimp=2*nbM;
  int dim=dimp+6;

  //Allocation of matrices table
  _TM= new double *** [_N+1];
  //First segment
  _TM[0] = new double ** [nbM];
  for(c=0;c<nbM;c++)
    {
      _TM[0][c] = new double * [nbl];
      _TM[0][c][0]= new double [nbl*nbc];
      for(i=1;i<nbl;i++)
	{
	  _TM[0][c][i] = _TM[0][c][i-1]+ nbc;
	}
    }
  //Last segment
  _TM[_N] = new double ** [nbM];
  for(c=0;c<nbM;c++)
    {
      _TM[_N][c] = new double * [nbl];
      _TM[_N][c][0]= new double [nbl*nbc];
      for(i=1;i<nbl;i++)
	{
	  _TM[_N][c][i] = _TM[_N][c][i-1]+ nbc;
	}
    }
  //Other segments
  for(m=1;m<_N;m++)
    {
      _TM[m] = new double ** [dimp];
      for(c=0;c<dimp;c++)
	{
	  _TM[m][c] = new double * [nbl];
	  _TM[m][c][0]= new double [nbl*nbc];
	  for(i=1;i<nbl;i++)
	    {
	      _TM[m][c][i] = _TM[m][c][i-1]+ nbc;
	    }
	}
    }


  double nd; 
  //Warning nd = sequence size - 1
  nd=double(_n)-1;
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
 
  //Center mid[i] of {tab[i], tab[i+1]}
  unsigned long * mid= new unsigned long [_N];
  for(i=0;i<_N;i++)
    {
      mid[i]=(tab[i]+tab[i+1])/2;
    }
  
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

  // Terms (sums) of M and B
  // Allocation
  // sumM[0][u][i][j]= \sum_{t=alpha[j]+1}^{mid[j]} \one_{u}(t/n)^i
  // sumM[1][u][i][j]= \sum_{t=mid[j]+1}^{alpha[j+1]} \one_{u}(t/n)^i
  // sumB[0][u][v][i][j]= \sum_{t=alpha[j]+1}^{mid[j]} \one_{uv}(t/n)^i
  // sumB[1][u][v][i][j]= \sum_{t=mid[j]+1}^{alpha[j+1]} \one_{uv}(t/n)^i
  // cf report

  int size = 2*_degree+1;

  double **** sumM= new double *** [2];
  sumM[0]= new double ** [nbl]; 
  sumM[1]= new double ** [nbl]; 
  for(u=0;u<nbl;u++)
    {
      sumM[0][u]= new double * [size];
      sumM[0][u][0]= new double  [size*_N];
      sumM[1][u]= new double * [size];
      sumM[1][u][0]= new double  [size*_N];
      for(i=1;i<size;i++)
	{
	  sumM[0][u][i] = sumM[0][u][i-1]+_N;
	  sumM[1][u][i] = sumM[1][u][i-1]+_N;
	}
      for(i=0;i<size;i++)
	{
	  for(j=0;j<N;j++)
	    {
	      sumM[0][u][i][j] = 0;
	      sumM[1][u][i][j] = 0; 
	    }
	}
    }

  double ***** sumB= new double **** [2];
  sumB[0]= new double *** [nbl]; 
  sumB[1]= new double *** [nbl]; 
  for(u=0;u<nbl;u++)
    {
      sumB[0][u]= new double ** [nbc];
      sumB[1][u]= new double ** [nbc];
      for(v=0;v<nbc;v++)
	{
	  sumB[0][u][v]= new double * [size];
	  sumB[0][u][v][0]= new double [size*_N];
	  sumB[1][u][v]= new double * [size];
	  sumB[1][u][v][0]= new double [size*_N];
     
	  for(i=1;i<size;i++)
	    {
	      sumB[0][u][v][i] = sumB[0][u][v][i-1]+_N;
	      sumB[1][u][v][i] = sumB[1][u][v][i-1]+_N;
	    } 
	  for(i=0;i<size;i++)
	    {
	      for(j=0;j<N;j++)
		{
		  sumB[0][u][v][i][j] = 0;
		  sumB[1][u][v][i][j] = 0;
		}
	    }
	}
    }

  //Initialisation of sumM and sumB
  int ud=0;
  for(i=1;i<_order;i++)
    {
      ud+=int(pow(double(_alphabet_size),i));
    }  
  int uf=ud+int(pow(double(_alphabet_size),i));

  double td; 
  double pt;
  //First segment
  for(t=_order;t<=mid[0];t++)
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
		  sumM[0][u-ud][j][0]+=pt;   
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
			  sumB[0][u-ud][v][j][0]+=pt;
			  pt=pt*td/nd;
			}
		    }
		}	    	     
	    }
	}
    }

  //Others segments
  for(k=0;k<_N-1;k++)
    {
      for(t=mid[k]+1;t<=tab[k+1];t++)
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
		      sumM[1][u-ud][j][k]+=pt;   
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
			      sumB[1][u-ud][v][j][k]+=pt;
			      pt=pt*td/nd;
			    }
			}
		    }	    	     
		}
	    }
	}
      for(t=tab[k+1]+1;t<=mid[k+1];t++)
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
		      sumM[0][u-ud][j][k+1]+=pt;   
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
			      sumB[0][u-ud][v][j][k+1]+=pt;
			      pt=pt*td/nd;
			    }
			}
		    }	    	     
		}
	    }
	}
    }

  //Last segment
  for(t=mid[_N-1]+1;t<=tab[_N];t++)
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
		  sumM[1][u-ud][j][_N-1]+=pt;   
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
			  sumB[1][u-ud][v][j][_N-1]+=pt;
			  pt=pt*td/nd;
			}
		    }
		}	    	     
	    }
	}
    }

  //=========================================
  if (VERBOSE)
    {
      //**** OK!!
      //       cout<<endl<<"Tab="<<endl;
      //       for(k=0;k<_N;k++)
      // 	{
      // 	  cout<<tab[k]<<" ";
      // 	}
      //       cout<<tab[k]<<endl;
      
      //**** OK!!
      //       cout<<endl<<"Mid="<<endl;
      //       for(k=0;k<_N;k++)
      // 	{
      // 	  cout<<mid[k]<<" ";
      // 	}
      //       cout<<endl;
      
      //**** OK!!
      //       cout<<endl<<"Alpha="<<endl;
      //       for(j=0;j<_N+1;j++)
      // 	{  
      // 	  for(i=0;i<nbM;i++)
      // 	    {
      // 	      cout<<alpha[i][j]<<" ";
      // 	    }
      // 	  cout<<endl;
      // 	}
      //       cout<<endl;
      
      //**** OK!!
      //       cout<<endl<<"sumM="<<endl;
      //       for(u=0;u<nbl;u++)
      // 	{
      // 	  for(i=0;i<size;i++)
      // 	    {
      // 	      for(j=0;j<N;j++)
      // 		{
      // 		  cout<<sumM[0][u][i][j]<<" ";
      // 		  cout<<sumM[1][u][i][j]<<" ";
      // 		}
      // 	      cout<<endl;
      // 	    }
      // 	  cout<<endl;
      // 	}
      
      //**** OK!!
      //       cout<<endl<<"sumB="<<endl;
      //       for(u=0;u<nbl;u++)
      // 	{
      // 	  for(v=0;v<nbc;v++)
      // 	    {
      // 	      for(i=0;i<size;i++)
      // 		{
      // 		  for(j=0;j<N;j++)
      // 		    {
      // 		      cout<<sumB[0][u][v][i][j]<<" ";
      // 		      cout<<sumB[1][u][v][i][j]<<" ";
      // 		    }
      // 		  cout<<endl;
      // 		}
      // 	      cout<<endl;
      // 	    }
      // 	  cout<<endl;
      // 	}
    }
  //========================================

  //==============================================================
  // Solve of systems to obtain matrices table MX=B
  //=============================================================
  // M and B allocation 

  double **** M = new double *** [_N+1];
  double **** B = new double *** [_N+1];

  //First segment: h_0^+
  M[0]= new double ** [nbl];
  for(c=0;c<nbl;c++)
    {
      M[0][c] = new double * [nbp];
      M[0][c][0] = new double [nbp*nbp];
      for(i=1;i<nbp;i++)
	{
	  M[0][c][i] = M[0][c][i-1]+nbp;
	}
      for(i=0;i<nbp;i++)
	{
	  for(j=0;j<nbp;j++)
	    {
	      M[0][c][i][j]=0;
	    } 
	} 
    }
   
  B[0]= new double ** [nbl]; 
  for(c=0;c<nbl;c++)
    {
      B[0][c] = new double * [nbc];
      B[0][c][0]= new double [nbc*nbp];
      for(i=1;i<nbc;i++)
	{
	  B[0][c][i] = B[0][c][i-1]+ nbp;
	}
      for(i=0;i<nbc;i++)
	{
	  for(j=0;j<nbp;j++)
	    {
	      B[0][c][i][j]=0;
	    }
	}
    }
   
  //Last segment: h_N^-
  M[_N]= new double ** [nbl];
  for(c=0;c<nbl;c++)
    {
      M[_N][c] = new double * [nbp];
      M[_N][c][0] = new double [nbp*nbp];
      for(i=1;i<nbp;i++)
	{
	  M[_N][c][i] = M[_N][c][i-1]+nbp;
	}
      for(i=0;i<nbp;i++)
	{
	  for(j=0;j<nbp;j++)
	    {
	      M[_N][c][i][j]=0;
	    } 
	} 
    }
   
  B[_N]= new double ** [nbl]; 
  for(c=0;c<nbl;c++)
    {
      B[_N][c] = new double * [nbc];
      B[_N][c][0]= new double [nbc*nbp];
      for(i=1;i<nbc;i++)
	{
	  B[_N][c][i] = B[_N][c][i-1]+ nbp;
	}
      for(i=0;i<nbc;i++)
	{
	  for(j=0;j<nbp;j++)
	    {
	      B[_N][c][i][j]=0;
	    }
	}
    }

  //M and B
  //Others segments
  for(m=1;m<_N;m++)
    {
      M[m]= new double ** [nbl];
      for(c=0;c<nbl;c++)
	{
	  M[m][c] = new double * [dim];
	  M[m][c][0] = new double [dim*dim];
	  for(i=1;i<dim;i++)
	    {
	      M[m][c][i] = M[m][c][i-1]+dim;
	    }
	  for(i=0;i<dim;i++)
	    {
	      for(j=0;j<dim;j++)
		{
		  M[m][c][i][j]=0;
		} 
	    } 
	}
    }

   for(m=1;m<_N;m++)
     {
       B[m]= new double ** [nbl]; 
       for(c=0;c<nbl;c++)
	 {
	   B[m][c] = new double * [nbc];
	   B[m][c][0]= new double [nbc*dim];
	   for(i=1;i<nbc;i++)
	     {
	       B[m][c][i] = B[m][c][i-1]+ dim;
	     }
	   for(i=0;i<nbc;i++)
	     {
	       for(j=0;j<dim;j++)
		 {
		   B[m][c][i][j]=0;
		 }
	     }
	 }
     }
   
  
   //First segment: h_0^+
   for(c=0;c<nbl;c++)
     {
       //M
       //Sigma_1
       for(i=0;i<nbM;i++)
	 {
	   for(j=0;j<nbM;j++)
	     {
	       M[0][c][j][i]=2*sumM[0][c][i+j][0];
	     }
	 }     
       //Sigma_2
       for(i=0;i<nbM;i++)
	 {
	   M[0][c][nbM][i]=alpha[i][1];
	 }
       for(i=1;i<nbM;i++)
	 {
	   M[0][c][nbp-1][i]=i*alpha[i-1][1];
	 }
       //Sigma_3
       for(j=0;j<nbM;j++)
	 {
	   M[0][c][j][nbM]=alpha[j][1];
	 }
       for(j=1;j<nbM;j++)
	 {
	   M[0][c][j][nbp-1]=j*alpha[j-1][1];
	 }
       //B
       for(v=0;v<nbc;v++)
	 {
	   for(i=0;i<nbM;i++)
	     {
	       B[0][c][v][i]=2*sumB[0][c][v][i][0];     
	     }
	 }
     }
   
   //Last segment: h_N^-
   for(c=0;c<nbl;c++)
     {
       //M
       //Sigma_1
       for(i=0;i<nbM;i++)
	 {
	   for(j=0;j<nbM;j++)
	     {
	       M[_N][c][j][i]=2*sumM[1][c][i+j][_N-1];
	     }
	 }     
       //Sigma_2
       for(i=0;i<nbM;i++)
	 {
	   M[_N][c][nbM][i]=alpha[i][_N-1];
	 }
       for(i=1;i<nbM;i++)
	 {
	   M[_N][c][nbp-1][i]=i*alpha[i-1][_N-1];
	 }
       //Sigma_3
       for(j=0;j<nbM;j++)
	 {
	   M[_N][c][j][nbM]=alpha[j][_N-1];
	 }
       for(j=1;j<nbM;j++)
	 {
	   M[_N][c][j][nbp-1]=j*alpha[j-1][_N-1];
	 }
       //B
       for(v=0;v<nbc;v++)
	 {
	   for(i=0;i<nbM;i++)
	     {
	       B[_N][c][v][i]=2*sumB[1][c][v][i][_N-1];     
	     }
	 }
    }

   //Others segments
   for(m=1;m<_N;m++)
     {
       for(c=0;c<nbl;c++)
	 {
	   //M       
	   //Sigma_1
	   for(i=0;i<nbM;i++)
	     {
	       for(j=0;j<nbM;j++)
		 {
		   M[m][c][j][i]=2*sumM[1][c][i+j][m-1];
		 }
	     }     
	   for(i=nbM;i<dimp;i++)
	     {
	       for(j=nbM;j<dimp;j++)
		 {
		   M[m][c][j][i]=2*sumM[0][c][(i-nbM)+(j-nbM)][m];
		 }
	     }     
	   //Sigma_2
	   for(j=0;j<nbM;j++)
	     {
	       M[m][c][dimp][j]=alpha[j][m-1];
	     }
	   for(j=1;j<nbM;j++)
	     {
	       M[m][c][dimp+1][j]=j*alpha[j-1][m-1];
	     }	   
	   for(j=nbM;j<dimp;j++)
	     {
	       M[m][c][dimp+2][j]=alpha[j-nbM][m+1];
	     }
	   for(j=nbM+1;j<dimp;j++)
	     {
	       M[m][c][dimp+3][j]=(j-nbM)*alpha[j-nbM-1][m+1];
	     }

	   for(j=0;j<nbM;j++)
	     {
	       M[m][c][dimp+4][j]=alpha[j][m];
	     }
	   for(j=nbM;j<dimp;j++)
	     {
	       M[m][c][dimp+4][j]=-alpha[j-nbM][m];
	     }

	   for(j=1;j<nbM;j++)
	     {
	       M[m][c][dimp+5][j]=j*alpha[j-1][m];
	     }	 
	   for(j=nbM+1;j<dimp;j++)
	     {
	       M[m][c][dimp+5][j]=-(j-nbM)*alpha[j-nbM-1][m];
	     }

	   //Sigma_3 
	   for(j=0;j<nbM;j++)
	     {
	       M[m][c][j][dimp]=alpha[j][m-1];
	     }
	   for(j=1;j<nbM;j++)
	     {
	       M[m][c][j][dimp+1]=j*alpha[j-1][m-1];
	     }	   
	   for(j=nbM;j<dimp;j++)
	     {
	       M[m][c][j][dimp+2]=alpha[j-nbM][m+1];
	     }
	   for(j=nbM+1;j<dimp;j++)
	     {
	       M[m][c][j][dimp+3]=(j-nbM)*alpha[j-nbM-1][m+1];
	     }

	   for(j=0;j<nbM;j++)
	     {
	       M[m][c][j][dimp+4]=alpha[j][m];
	     }
	   for(j=nbM;j<dimp;j++)
	     {
	       M[m][c][j][dimp+4]=-alpha[j-nbM][m];
	     }

	   for(j=1;j<nbM;j++)
	     {
	       M[m][c][j][dimp+5]=j*alpha[j-1][m];
	     }	 
	   for(j=nbM+1;j<dimp;j++)
	     {
	       M[m][c][j][dimp+5]=-(j-nbM)*alpha[j-nbM-1][m];
	     }

	   //B
	   for(v=0;v<nbc;v++)
	     {
	       for(i=0;i<nbM;i++)
		 {
		   B[m][c][v][i]=2*sumB[1][c][v][i][m-1];
		 }
	       for(i=nbM;i<dimp;i++)
		 {
		   B[m][c][v][i]=2*sumB[0][c][v][i-nbM][m];
		 }
	     }
	 }
     }

   //ESSAI 
   cout<<"M Segment 0"<<endl;
   for(u=0;u<nbl;u++)
     {
       for(i=0;i<nbp;i++)
	 {
	   for(j=0;j<nbp;j++)
	     {
	       cout<<M[0][u][j][i]<<" ";
	     }
	   cout<<endl;
	 }
       cout<<endl;
     }
   
   for(m=1;m<_N;m++)
     {
       cout<<"M Segment "<<m<<endl;
       for(u=0;u<nbl;u++)
	 {
	   for(i=0;i<dim;i++)
	     {
	       for(j=0;j<dim;j++)
		 {
		   cout<<M[m][u][j][i]<<" ";
		 }
	       cout<<endl;
	     }
	   cout<<endl;
	 }
     }

   cout<<"M Segment N"<<endl;
   for(u=0;u<nbl;u++)
     {
       for(i=0;i<nbp;i++)
	 {
	   for(j=0;j<nbp;j++)
	     {
	       cout<<M[N][u][j][i]<<" ";
	     }
	   cout<<endl;
	 }
       cout<<endl;
     }

   //=====================================
   
   //Solve the system
   //----------------
   
   //First and last segments: h_0^+ and h_N^-
   int NN=nbp;
   int nrhs=nbc;
   int lda=nbp;
   int ldb=nbp;
   int info;
   int * ipiv = new int[NN];

   //First segment: h_0^+ 
   for(c=0;c<nbl;c++)
     {
       dgesv_( NN, nrhs, M[0][c][0], lda, ipiv, B[0][c][0], ldb, info );
     }
   //Last segment: h_N^-
   for(c=0;c<nbl;c++)
     {
       dgesv_( NN, nrhs, M[_N][c][0], lda, ipiv, B[_N][c][0], ldb, info );
     } 
   delete[] ipiv;  
  
   //Others segments
   NN=dim;
   nrhs=nbc;
   lda=dim;
   ldb=dim;
   int * ipiv2 = new int[NN];
   for(m=1;m<_N;m++)
     {
       for(c=0;c<nbl;c++)
	 {
	   dgesv_( NN, nrhs, M[m][c][0], lda, ipiv2, B[m][c][0], ldb, info );
	 } 
     }
   delete[] ipiv2;  

   //Solution of the system
   //----------------------  
   
   //First segment 
   for(c=0;c<nbM;c++)
     {
       for(i=0;i<nbl;i++)
	 {
	   for(j=0;j<nbc;j++)
	     {
	       _TM[0][c][i][j]=B[0][i][j][c];
	     }
	 }
     }
   //Last segment
   for(c=0;c<nbM;c++)
     {
       for(i=0;i<nbl;i++)
	 {
	   for(j=0;j<nbc;j++)
	     {
	       _TM[_N][c][i][j]=B[_N][i][j][c];
	     }
	 }
     }
   //Other segments
   for(m=1;m<_N;m++)
     {
       for(c=0;c<dimp;c++)
	 {
	   for(i=0;i<nbl;i++)
	     {
	       for(j=0;j<nbc;j++)
		 {
		   _TM[m][c][i][j]=B[m][i][j][c];
		 }
	     }
	 }
     }


   if(VERBOSE)
     {
       cout<<endl<<"TM="<<endl;

       //First segment
       cout<<"segment 0"<<endl;
       for(c=0;c<nbM;c++)
	 {
	   for(i=0;i<nbl;i++)
	     {
	       for(j=0;j<nbc;j++)
		 {
		   cout<<_TM[0][c][i][j]<<" ";
		 }
	     }
	   cout<<endl;
	 }
       cout<<endl;

       //Other segments
       for(m=1;m<_N;m++)
	 {
	   cout<<"segment "<<m<<endl;
	   for(c=0;c<dimp;c++)
	     {
	       for(i=0;i<nbl;i++)
		 {
		   for(j=0;j<nbc;j++)
		     {
		       cout<<_TM[m][c][i][j]<<" ";
		     }
		 }
	       cout<<endl;
	     }
	   cout<<endl;
	 }

       //Last segment
       cout<<"segment "<<_N<<endl;
       for(c=0;c<nbM;c++)
	 {
	   for(i=0;i<nbl;i++)
	     {
	       for(j=0;j<nbc;j++)
		 {
		   cout<<_TM[_N][c][i][j]<<" ";
		 }
	     }
	   cout<<endl;
	 }
       cout<<endl;
     }

   //=====================================
  
   //free

   delete[] tab;
   delete[] mid;

   for(u=0;u<nbl;u++)
     {
       delete[] sumM[0][u][0];
       delete[] sumM[0][u];
       delete[] sumM[1][u][0];
       delete[] sumM[1][u];
       for(v=0;v<nbc;v++)
 	 {
 	   delete[] sumB[0][u][v][0];
 	   delete[] sumB[0][u][v]; 
	   delete[] sumB[1][u][v][0];
 	   delete[] sumB[1][u][v];
 	 }
       delete[] sumB[0][u];
       delete[] sumB[1][u];
     }   
   delete[] sumM[0];
   delete[] sumB[0]; 
   delete[] sumM[1];
   delete[] sumB[1];
   delete[] sumM;
   delete[] sumB;
   delete[] alpha[0];
   delete[] alpha;

   for(m=0;m<_N+1;m++)
     {
       for(c=0;c<nbl;c++)
	 {    
	   delete[] M[m][c][0];
	   delete[] M[m][c];
	   delete[] B[m][c][0];
	   delete[] B[m][c];
	 }
       delete[] M[m];
       delete[] B[m];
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

Splines_H::Splines_H
(const SequenceSet & seqset, int N)
: Drifting_Markov(seqset)
{
    int i,j,k,c,m,u,v,t;

  //Initialization of private members
  _N=N;
  _degree=3; 

  int nbM=_degree+1;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  _K=nbM*nbl*(nbc-1)*2*_N; 

  int nbp=nbM+2;
  int dim=2*nbM+6;
  int dimp=2*nbM;
  
  //Allocation of matrices table
  _TM= new double *** [_N+1];
  //First segment
  _TM[0] = new double ** [nbM];
  for(c=0;c<nbM;c++)
    {
      _TM[0][c] = new double * [nbl];
      _TM[0][c][0]= new double [nbl*nbc];
      for(i=1;i<nbl;i++)
	{
	  _TM[0][c][i] = _TM[0][c][i-1]+ nbc;
	}
    }
  //Last segment
  _TM[_N] = new double ** [nbM];
  for(c=0;c<nbM;c++)
    {
      _TM[_N][c] = new double * [nbl];
      _TM[_N][c][0]= new double [nbl*nbc];
      for(i=1;i<nbl;i++)
	{
	  _TM[_N][c][i] = _TM[_N][c][i-1]+ nbc;
	}
    }
  //Other segments
  for(m=1;m<_N;m++)
    {
      _TM[m] = new double ** [dimp];
      for(c=0;c<dimp;c++)
	{
	  _TM[m][c] = new double * [nbl];
	  _TM[m][c][0]= new double [nbl*nbc];
	  for(i=1;i<nbl;i++)
	    {
	      _TM[m][c][i] = _TM[m][c][i-1]+ nbc;
	    }
	}
    }
 
  //Allocation of matrices table
  double **** TM= new double *** [_N+1];
  //First segment
  TM[0] = new double ** [nbM];
  for(c=0;c<nbM;c++)
    {
      TM[0][c] = new double * [nbl];
      TM[0][c][0]= new double [nbl*nbc];
      for(i=1;i<nbl;i++)
	{
	  TM[0][c][i] = TM[0][c][i-1]+ nbc;
	}
    }
  //Last segment
  TM[_N] = new double ** [nbM];
  for(c=0;c<nbM;c++)
    {
      TM[_N][c] = new double * [nbl];
      TM[_N][c][0]= new double [nbl*nbc];
      for(i=1;i<nbl;i++)
	{
	  TM[_N][c][i] = TM[_N][c][i-1]+ nbc;
	}
    }
  //Other segments
  for(m=1;m<_N;m++)
    {
      TM[m] = new double ** [dimp];
      for(c=0;c<dimp;c++)
	{
	  TM[m][c] = new double * [nbl];
	  TM[m][c][0]= new double [nbl*nbc];
	  for(i=1;i<nbl;i++)
	    {
	      TM[m][c][i] = TM[m][c][i-1]+ nbc;
	    }
	}
    }

  //Initialization of matrices table _TM to zero
  //First segment 
  for(c=0;c<nbM;c++)
    {
      for(i=0;i<nbl;i++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      _TM[0][c][i][j]=0;
	    }
	}
    }
  //Last segment
  for(c=0;c<nbM;c++)
    {
      for(i=0;i<nbl;i++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      _TM[_N][c][i][j]=0;
	    }
	}
    }
  //Other segments
  for(m=1;m<_N;m++)
    {
      for(c=0;c<dimp;c++)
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

  double nd; 
  //Warning nd = sequence size - 1
  nd=double(_n)-1;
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
 
  //Center mid[i] of {tab[i], tab[i+1]}
  unsigned long * mid= new unsigned long [_N];
  for(i=0;i<_N;i++)
    {
      mid[i]=(tab[i]+tab[i+1])/2;
    }
  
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

  // M and B allocation

  double **** M = new double *** [_N+1];
  double **** B = new double *** [_N+1];

  //First segment: h_0^+
  M[0]= new double ** [nbl];
  for(c=0;c<nbl;c++)
    {
      M[0][c] = new double * [nbp];
      M[0][c][0] = new double [nbp*nbp];
      for(i=1;i<nbp;i++)
	{
	  M[0][c][i] = M[0][c][i-1]+nbp;
	}
      for(i=0;i<nbp;i++)
	{
	  for(j=0;j<nbp;j++)
	    {
	      M[0][c][i][j]=0;
	    } 
	} 
    }
   
  B[0]= new double ** [nbl]; 
  for(c=0;c<nbl;c++)
    {
      B[0][c] = new double * [nbc];
      B[0][c][0]= new double [nbc*nbp];
      for(i=1;i<nbc;i++)
	{
	  B[0][c][i] = B[0][c][i-1]+ nbp;
	}
      for(i=0;i<nbc;i++)
	{
	  for(j=0;j<nbp;j++)
	    {
	      B[0][c][i][j]=0;
	    }
	}
    }
   
  //Last segment: h_N^-
  M[_N]= new double ** [nbl];
  for(c=0;c<nbl;c++)
    {
      M[_N][c] = new double * [nbp];
      M[_N][c][0] = new double [nbp*nbp];
      for(i=1;i<nbp;i++)
	{
	  M[_N][c][i] = M[_N][c][i-1]+nbp;
	}
      for(i=0;i<nbp;i++)
	{
	  for(j=0;j<nbp;j++)
	    {
	      M[_N][c][i][j]=0;
	    } 
	} 
    }
   
  B[_N]= new double ** [nbl]; 
  for(c=0;c<nbl;c++)
    {
      B[_N][c] = new double * [nbc];
      B[_N][c][0]= new double [nbc*nbp];
      for(i=1;i<nbc;i++)
	{
	  B[_N][c][i] = B[_N][c][i-1]+ nbp;
	}
      for(i=0;i<nbc;i++)
	{
	  for(j=0;j<nbp;j++)
	    {
	      B[_N][c][i][j]=0;
	    }
	}
    }

  //Others segments
  for(m=1;m<_N;m++)
    {
      M[m]= new double ** [nbl];
      for(c=0;c<nbl;c++)
	{
	  M[m][c] = new double * [dim];
	  M[m][c][0] = new double [dim*dim];
	  for(i=1;i<dim;i++)
	    {
	      M[m][c][i] = M[m][c][i-1]+dim;
	    }
	  for(i=0;i<dim;i++)
	    {
	      for(j=0;j<dim;j++)
		{
		  M[m][c][i][j]=0;
		} 
	    } 
	}
    }

  for(m=1;m<_N;m++)
    {
      B[m]= new double ** [nbl]; 
      for(c=0;c<nbl;c++)
	{
	  B[m][c] = new double * [nbc];
	  B[m][c][0]= new double [nbc*dim];
	  for(i=1;i<nbc;i++)
	    {
	      B[m][c][i] = B[m][c][i-1]+ dim;
	    }
	  for(i=0;i<nbc;i++)
	    {
	      for(j=0;j<dim;j++)
		{
		  B[m][c][i][j]=0;
		}
	    }
	}
    }

  // Terms (sums) of M and B
  // Allocation
  // sumM[0][u][i][j]= \sum_{t=alpha[j]+1}^{mid[j]} \one_{u}(t/n)^i
  // sumM[1][u][i][j]= \sum_{t=mid[j]+1}^{alpha[j+1]} \one_{u}(t/n)^i
  // sumB[0][u][v][i][j]= \sum_{t=alpha[j]+1}^{mid[j]} \one_{uv}(t/n)^i
  // sumB[1][u][v][i][j]= \sum_{t=mid[j]+1}^{alpha[j+1]} \one_{uv}(t/n)^i
  // cf report


  int size = _degree*2+1;

  double **** sumM= new double *** [2];
  sumM[0]= new double ** [nbl]; 
  sumM[1]= new double ** [nbl]; 
  for(u=0;u<nbl;u++)
    {
      sumM[0][u]= new double * [size];
      sumM[0][u][0]= new double  [size*_N];
      sumM[1][u]= new double * [size];
      sumM[1][u][0]= new double  [size*_N];
      for(i=1;i<size;i++)
	{
	  sumM[0][u][i] = sumM[0][u][i-1]+_N;
	  sumM[1][u][i] = sumM[1][u][i-1]+_N;
	}
      for(i=0;i<size;i++)
	{
	  for(j=0;j<N;j++)
	    {
	      sumM[0][u][i][j] = 0;
	      sumM[1][u][i][j] = 0; 
	    }
	}
    }

  double ***** sumB= new double **** [2];
  sumB[0]= new double *** [nbl]; 
  sumB[1]= new double *** [nbl]; 
  for(u=0;u<nbl;u++)
    {
      sumB[0][u]= new double ** [nbc];
      sumB[1][u]= new double ** [nbc];
      for(v=0;v<nbc;v++)
	{
	  sumB[0][u][v]= new double * [size];
	  sumB[0][u][v][0]= new double [size*_N];
	  sumB[1][u][v]= new double * [size];
	  sumB[1][u][v][0]= new double [size*_N];
     
	  for(i=1;i<size;i++)
	    {
	      sumB[0][u][v][i] = sumB[0][u][v][i-1]+_N;
	      sumB[1][u][v][i] = sumB[1][u][v][i-1]+_N;
	    } 
	  for(i=0;i<size;i++)
	    {
	      for(j=0;j<N;j++)
		{
		  sumB[0][u][v][i][j] = 0;
		  sumB[1][u][v][i][j] = 0;
		}
	    }
	}
    }



  //****************************
  //****************************
  //  Boucle sur les séquences
  //****************************
  //****************************
    
  int ns;
  int nbs=seqset.tell_nb_sequence(); 
  int d = _degree;
  int ud,uf; 
  double td, pt;

  for(ns=0;ns<nbs;ns++)//label(bseq)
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

      //First segment: h_0^+
      for(c=0;c<nbl;c++)
	{
	  for(i=0;i<nbp;i++)
	    {
	      for(j=0;j<nbp;j++)
		{
		  M[0][c][i][j]=0;
		} 
	    } 
	}
   
      for(c=0;c<nbl;c++)
	{
	  for(i=0;i<nbc;i++)
	    {
	      for(j=0;j<nbp;j++)
		{
		  B[0][c][i][j]=0;
		}
	    }
	}

  
      //Last segment: h_N^-
      for(c=0;c<nbl;c++)
	{
	  for(i=0;i<nbp;i++)
	    {
	      for(j=0;j<nbp;j++)
		{
		  M[_N][c][i][j]=0;
		} 
	    } 
	}
   
      for(c=0;c<nbl;c++)
	{
	  for(i=0;i<nbc;i++)
	    {
	      for(j=0;j<nbp;j++)
		{
		  B[_N][c][i][j]=0;
		}
	    }
	}

      //Others segments
      for(m=1;m<_N;m++)
	{
	  for(c=0;c<nbl;c++)
	    {
	      for(i=0;i<dim;i++)
		{
		  for(j=0;j<dim;j++)
		    {
		      M[m][c][i][j]=0;
		    } 
		} 
	    }
	}
     
      for(m=1;m<_N;m++)
	{
	  for(c=0;c<nbl;c++)
	    {
	      for(i=0;i<nbc;i++)
		{
		  for(j=0;j<dim;j++)
		    {
		      B[m][c][i][j]=0;
		    }
		}
	    }
	}
      
      //sumM and sumB
      for(u=0;u<nbl;u++)
	{
	  for(i=0;i<size;i++)
	    {
	      for(j=0;j<N;j++)
		{
		  sumM[0][u][i][j] = 0;
		  sumM[1][u][i][j] = 0; 
		}
	    }
	}
      
      for(u=0;u<nbl;u++)
	{ 
	  for(v=0;v<nbc;v++)
	    {
	      for(i=0;i<size;i++)
		{
		  for(j=0;j<N;j++)
		    {
		      sumB[0][u][v][i][j] = 0;
		      sumB[1][u][v][i][j] = 0;
		    }
		}
	    }
	}  

      //Initialisation of sumM and sumB
      ud=0;
      for(i=1;i<_order;i++)
	{
	  ud+=int(pow(double(_alphabet_size),i));
	}  
      uf=ud+int(pow(double(_alphabet_size),i));
      //First segment
      for(t=_order;t<=mid[0];t++)
	{ 
	  // 	  //OK
	  // 	  if(VERBOSE)
	  // 	    {
	  // 	      //***** Cutting of the sequence
	  // 	      cout<<seqset(ns).tell_code(t)/_alphabet_size-1;
	  // 	    }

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
		      sumM[0][u-ud][j][0]+=pt;   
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
			      sumB[0][u-ud][v][j][0]+=pt;
			      pt=pt*td/nd;
			    }
			}
		    }	    	     
		}
	    }
	}
      //Others segments
      for(k=0;k<_N-1;k++)
	{
	  // 	  //OK
	  // 	  if(VERBOSE)
	  // 	    {
	  // 	      //***** Cutting of the sequence
	  // 	      cout<<"/";
	  // 	    }
	  for(t=mid[k]+1;t<=tab[k+1];t++)
	    {  
	      // 	      //OK
	      // 	      if(VERBOSE)
	      // 		{
	      // 		  //***** Cutting of the sequence
	      // 		  cout<<seqset(ns).tell_code(t)/_alphabet_size-1;
	      // 		}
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
			  sumM[1][u-ud][j][k]+=pt;   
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
				  sumB[1][u-ud][v][j][k]+=pt;
				  pt=pt*td/nd;
				}
			    }
			}	    	     
		    }
		}
	    }
	  // 	  //OK
	  // 	  if(VERBOSE)
	  // 	    {
	  // 	      //***** Cutting of the sequence
	  // 	      cout<<"/";
	  // 	    }
	  for(t=tab[k+1]+1;t<=mid[k+1];t++)
	    {  
	      // 	      //OK
	      // 	      if(VERBOSE)
	      // 		{
	      // 		  //***** Cutting of the sequence
	      // 		  cout<<seqset(ns).tell_code(t)/_alphabet_size-1;	      
	      // 		}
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
			  sumM[0][u-ud][j][k+1]+=pt;   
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
				  sumB[0][u-ud][v][j][k+1]+=pt;
				  pt=pt*td/nd;
				}
			    }
			}	    	     
		    }
		}
	    }
	}

      //Last segment
      //       //OK
      //       if(VERBOSE)
      // 	{
      // 	  //***** Cutting of the sequence
      // 	  cout<<"/";
      // 	}
      for(t=mid[_N-1]+1;t<=tab[_N];t++)
	{  
	  // 	  //OK
	  // 	  if(VERBOSE)
	  // 	    {
	  // 	      //***** Cutting of the sequence
	  // 	      cout<<seqset(ns).tell_code(t)/_alphabet_size-1;
	  // 	    }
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
		      sumM[1][u-ud][j][_N-1]+=pt;   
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
			      sumB[1][u-ud][v][j][_N-1]+=pt;
			      pt=pt*td/nd;
			    }
			}
		    }	    	     
		}
	    }
	}

      //==============================================================
      // Solve of systems to obtain matrices table MX=B
      //=============================================================
 
      // Terms (sums) of M and B
      // Allocation
      // Je sais c'est moche, mais va faire autrement pour l'instant...

      //First segment: h_0^+
      for(c=0;c<nbl;c++)
	{
	  //M
	  //Sigma_1
	  for(i=0;i<nbM;i++)
	    {
	      for(j=0;j<nbM;j++)
		{
		  M[0][c][j][i]=2*sumM[0][c][i+j][0];
		}
	    }     
	  //Sigma_2
	  for(i=0;i<nbM;i++)
	    {
	      M[0][c][nbM][i]=alpha[i][1];
	    }
	  for(i=1;i<nbM;i++)
	    {
	      M[0][c][nbp-1][i]=i*alpha[i-1][1];
	    }
	  //Sigma_3
	  for(j=0;j<nbM;j++)
	    {
	      M[0][c][j][nbM]=alpha[j][1];
	    }
	  for(j=1;j<nbM;j++)
	    {
	      M[0][c][j][nbp-1]=j*alpha[j-1][1];
	    }
	  //B
	  for(v=0;v<nbc;v++)
	    {
	      for(i=0;i<nbM;i++)
		{
		  B[0][c][v][i]=2*sumB[0][c][v][i][0];     
		}
	    }
	}

      //Last segment: h_N^-
      for(c=0;c<nbl;c++)
	{
	  //M
	  //Sigma_1
	  for(i=0;i<nbM;i++)
	    {
	      for(j=0;j<nbM;j++)
		{
		  M[_N][c][j][i]=2*sumM[1][c][i+j][_N-1];
		}
	    }     
	  //Sigma_2
	  for(i=0;i<nbM;i++)
	    {
	      M[_N][c][nbM][i]=alpha[i][_N-1];
	    }
	  for(i=1;i<nbM;i++)
	    {
	      M[_N][c][nbp-1][i]=i*alpha[i-1][_N-1];
	    }
	  //Sigma_3
	  for(j=0;j<nbM;j++)
	    {
	      M[_N][c][j][nbM]=alpha[j][_N-1];
	    }
	  for(j=1;j<nbM;j++)
	    {
	      M[_N][c][j][nbp-1]=j*alpha[j-1][_N-1];
	    }
	  //B
	  for(v=0;v<nbc;v++)
	    {
	      for(i=0;i<nbM;i++)
		{
		  B[_N][c][v][i]=2*sumB[1][c][v][i][_N-1];     
		}
	    }
	}

      //Others segments
      for(m=1;m<_N;m++)
	{
	  for(c=0;c<nbl;c++)
	    {
	      //M       
	      //Sigma_1
	      for(i=0;i<nbM;i++)
		{
		  for(j=0;j<nbM;j++)
		    {
		      M[m][c][j][i]=2*sumM[1][c][i+j][m-1];
		    }
		}     
	      for(i=nbM;i<dimp;i++)
		{
		  for(j=nbM;j<dimp;j++)
		    {
		      M[m][c][j][i]=2*sumM[0][c][(i-nbM)+(j-nbM)][m];
		    }
		}     
	      //Sigma_2
	      for(j=0;j<nbM;j++)
		{
		  M[m][c][dimp][j]=alpha[j][m-1];
		}
	      for(j=1;j<nbM;j++)
		{
		  M[m][c][dimp+1][j]=j*alpha[j-1][m-1];
		}	   
	      for(j=nbM;j<dimp;j++)
		{
		  M[m][c][dimp+2][j]=alpha[j-nbM][m-1];
		}
	      for(j=nbM+1;j<dimp;j++)
		{
		  M[m][c][dimp+3][j]=(j-nbM)*alpha[j-nbM-1][m-1];
		}
	      for(j=0;j<nbM;j++)
		{
		  M[m][c][dimp+4][j]=alpha[j][m];
		}
	      for(j=nbM;j<dimp;j++)
		{
		  M[m][c][dimp+5][j]=-alpha[j-nbM][m];
		}
	      for(j=1;j<nbM;j++)
		{
		  M[m][c][dimp+4][j]=-j*alpha[j-1][m-1];
		}
	      for(j=nbM+1;j<dimp;j++)
		{
		  M[m][c][dimp+5][j]=-(j-nbM)*alpha[j-nbM-1][m-1];
		}

	      //Sigma_3 
	      for(j=0;j<nbM;j++)
		{
		  M[m][c][j][dimp]=alpha[j][m-1];
		}
	      for(j=1;j<nbM;j++)
		{
		  M[m][c][j][dimp+1]=j*alpha[j-1][m-1];
		}	   
	      for(j=nbM;j<dimp;j++)
		{
		  M[m][c][j][dimp+2]=alpha[j-nbM][m-1];
		}
	      for(j=nbM+1;j<dimp;j++)
		{
		  M[m][c][j][dimp+3]=(j-nbM)*alpha[j-nbM-1][m-1];
		}
	      for(j=0;j<nbM;j++)
		{
		  M[m][c][j][dimp+4]=alpha[j][m];
		}
	      for(j=nbM;j<dimp;j++)
		{
		  M[m][c][j][dimp+5]=-alpha[j-nbM][m];
		}
	      for(j=1;j<nbM;j++)
		{
		  M[m][c][j][dimp+4]=-j*alpha[j-1][m-1];
		}
	      for(j=nbM+1;j<dimp;j++)
		{
		  M[m][c][j][dimp+5]=-(j-nbM)*alpha[j-nbM-1][m-1];
		}

	      //B
	      for(v=0;v<nbc;v++)
		{
		  for(i=0;i<nbM;i++)
		    {
		      B[m][c][v][i]=2*sumB[1][c][v][i][m-1];
		    }
		  for(i=nbM;i<dimp;i++)
		    {
		      B[m][c][v][i]=2*sumB[0][c][v][i-nbM][m];
		    }
		}
	    }
	}

      //       //OK
      //       if(VERBOSE)
      // 	{ 
      // 	  //MATRICE
      // 	  cout<<"M="<<endl;
      // 	  //First segment: h_0^+ 
      // 	  cout<<"segment 0"<<endl;
      // 	  for(c=0;c<nbl;c++)
      // 	    {
      // 	      for(i=0;i<nbM;i++)
      // 		{
      // 		  for(j=0;j<nbM;j++)
      // 		    {
      // 		      cout<<M[0][c][j][i]<<" ";
      // 		    }
      // 		  cout<<endl;
      // 		}
      // 	      cout<<endl; 
      // 	    }
      // 	  cout<<endl;


      // 	  //Others segments
      // 	  for(m=1;m<_N;m++)
      // 	    {
      // 	      cout<<"segment "<<m<<endl;
      // 	      for(c=0;c<nbl;c++)
      // 		{
      // 		  for(i=0;i<dim;i++)
      // 		    {
      // 		      for(j=0;j<dim;j++)
      // 			{
      // 			  cout<<M[m][c][j][i]<<" ";
      // 			}
      // 		      cout<<endl;
      // 		    }
      // 		  cout<<endl;
      // 		}
      // 	      cout<<endl;
      // 	    }



      // 	  //Last segment: h_N^- 
      // 	  cout<<"segment "<<_N<<endl;
      // 	  for(c=0;c<nbl;c++)
      // 	    {
      // 	      for(i=0;i<nbM;i++)
      // 		{
      // 		  for(j=0;j<nbM;j++)
      // 		    {
      // 		      cout<<M[_N][c][j][i]<<" ";
      // 		    }
      // 		  cout<<endl;
      // 		}
      // 	      cout<<endl; 
      // 	    }
      // 	  cout<<endl; 

      // 	  //SECONDS MEMBRES
      // 	  cout<<"B="<<endl;
      // 	  //First segment: h_0^+ 
      // 	  cout<<"segment 0"<<endl;
      // 	  for(c=0;c<nbl;c++)
      // 	    {
      // 	      for(i=0;i<nbc;i++)
      // 		{
      // 		  for(j=0;j<nbM;j++)
      // 		    {	
      // 		      cout<<B[0][c][i][j]<<" ";		
      // 		    }
      // 		  cout<<endl; 
      // 		}
      // 	      cout<<endl;
      // 	    }
      // 	  cout<<endl;


      // 	  //Others segments
      // 	  for(m=1;m<_N;m++)
      // 	    {
      // 	      cout<<"segment "<<m<<endl;
      // 	      for(c=0;c<nbl;c++)
      // 		{
      // 		  for(i=0;i<nbc;i++)
      // 		    {
      // 		      for(j=0;j<dim;j++)
      // 			{
      // 			  cout<<B[m][c][i][j]<<" ";
      // 			}
      // 		      cout<<endl;
      // 		    }
      // 		  cout<<endl;
      // 		}
      // 	      cout<<endl;
      // 	    }



      // 	  //Last segment: h_N^- 
      // 	  cout<<"segment "<<_N<<endl;
      // 	  for(c=0;c<nbl;c++)
      // 	    {
      // 	      for(i=0;i<nbc;i++)
      // 		{
      // 		  for(j=0;j<nbM;j++)
      // 		    {
      // 		      cout<<B[_N][c][i][j]<<" ";
      // 		    }
      // 		  cout<<endl;
      // 		}
      // 	      cout<<endl; 
      // 	    }
      // 	  cout<<endl; 
      // 	}
      //=====================================
   
      //Solve the system
      //----------------
   
      //First and last segments: h_0^+ and h_N^-
      int NN=nbp;
      int nrhs=nbc;
      int lda=nbp;
      int ldb=nbp;
      int info;
      int * ipiv = new int[NN];
      //First segment: h_0^+ 
      for(c=0;c<nbl;c++)
	{
	  dgesv_( NN, nrhs, M[0][c][0], lda, ipiv, B[0][c][0], ldb, info );
	}
      //Last segment: h_N^-
      for(c=0;c<nbl;c++)
	{
	  dgesv_( NN, nrhs, M[_N][c][0], lda, ipiv, B[_N][c][0], ldb, info );
	} 
      delete[] ipiv;  
  
      //Others segments
      NN=dim;
      nrhs=nbc;
      lda=dim;
      ldb=dim;
      int * ipiv2 = new int[NN];
      for(m=1;m<_N;m++)
	{
	  for(c=0;c<nbl;c++)
	    {
	      dgesv_( NN, nrhs, M[m][c][0], lda, ipiv2, B[m][c][0], ldb, info );
	    } 
	}
      delete[] ipiv2;  

      //Solution of the system
      //----------------------  
   
      //First segment 
      for(c=0;c<nbM;c++)
	{
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<nbc;j++)
		{
		  TM[0][c][i][j]=B[0][i][j][c];
		  _TM[0][c][i][j]+=TM[0][c][i][j];
		}
	    }
	}
      //Last segment
      for(c=0;c<nbM;c++)
	{
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<nbc;j++)
		{
		  TM[_N][c][i][j]=B[_N][i][j][c];
		  _TM[_N][c][i][j]+=TM[_N][c][i][j];
		}
	    }
	}
      //Other segments
      for(m=1;m<_N;m++)
	{
	  for(c=0;c<dimp;c++)
	    {
	      for(i=0;i<nbl;i++)
		{
		  for(j=0;j<nbc;j++)
		    {
		      TM[m][c][i][j]=B[m][i][j][c];
		      _TM[m][c][i][j]+=TM[m][c][i][j];
		    }
		}
	    }
	}
    }//end(bseq)

  //***********************************
  //***********************************
  //  Fin  de Boucle sur les séquences
  //***********************************
  //***********************************
  
  //Divide _TM by the number of sequences
  //First segment 
  for(c=0;c<nbM;c++)
    {
      for(i=0;i<nbl;i++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      _TM[0][c][i][j]=_TM[0][c][i][j]/double(nbs);
	    }
	}
    }
  //Last segment
  for(c=0;c<nbM;c++)
    {
      for(i=0;i<nbl;i++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      _TM[_N][c][i][j]=_TM[_N][c][i][j]/double(nbs);
	    }
	}
    }
  //Other segments
  for(m=1;m<_N;m++)
    {
      for(c=0;c<dimp;c++)
	{
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<nbc;j++)
		{
		  _TM[m][c][i][j]=_TM[m][c][i][j]/double(nbs);
		}
	    }
	}
    }


  if(VERBOSE)
    {
      cout<<endl<<"TM="<<endl;

      //First segment
      cout<<"segment 0"<<endl;
      for(c=0;c<nbM;c++)
	{
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<nbc;j++)
		{
		  cout<<_TM[0][c][i][j]<<" ";
		}
	    }
	  cout<<endl;
	}
      cout<<endl;

      //Other segments
      for(m=1;m<_N;m++)
	{
	  cout<<"segment "<<m<<endl;
	  for(c=0;c<dimp;c++)
	    {
	      for(i=0;i<nbl;i++)
		{
		  for(j=0;j<nbc;j++)
		    {
		      cout<<_TM[m][c][i][j]<<" ";
		    }
		}
	      cout<<endl;
	    }
	  cout<<endl;
	}

      //Last segment
      cout<<"segment "<<_N<<endl;
      for(c=0;c<nbM;c++)
	{
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<nbc;j++)
		{
		  cout<<_TM[_N][c][i][j]<<" ";
		}
	    }
	  cout<<endl;
	}
      cout<<endl;
    }

  //=====================================
  
  //free

  delete[] tab;
  delete[] mid;

  for(u=0;u<nbl;u++)
    {
      delete[] sumM[0][u][0];
      delete[] sumM[0][u];
      delete[] sumM[1][u][0];
      delete[] sumM[1][u];
      for(v=0;v<nbc;v++)
	{
	  delete[] sumB[0][u][v][0];
	  delete[] sumB[0][u][v]; 
	  delete[] sumB[1][u][v][0];
	  delete[] sumB[1][u][v];
	}
      delete[] sumB[0][u];
      delete[] sumB[1][u];
    }   
  delete[] sumM[0];
  delete[] sumB[0]; 
  delete[] sumM[1];
  delete[] sumB[1];
  delete[] sumM;
  delete[] sumB;
  delete[] alpha[0];
  delete[] alpha;

  for(m=0;m<_N+1;m++)
    {
      for(c=0;c<nbl;c++)
	{    
	  delete[] M[m][c][0];
	  delete[] M[m][c];
	  delete[] B[m][c][0];
	  delete[] B[m][c];
	}
      delete[] M[m];
      delete[] B[m];
    }
  delete[] M;
  delete[] B;

  //TM
  //First and last segment
  for (c=0;c<nbM;c++)
    {
      delete[] TM[0][c][0];
      delete[] TM[0][c];
      delete[] TM[_N][c][0];
      delete[] TM[_N][c];
    }
  delete[] TM[0]; 
  delete[] TM[_N];
  
  //Others segments
  for(m=1;m<_N;m++)
    {
      for (c=0;c<dimp;c++)
	{
	  delete[] TM[m][c][0];
	  delete[] TM[m][c];
	}
    
      delete[] TM[m];
    }
  
  delete[] TM; 


}





//====================================================================================
//====================================================================================

Splines_H::Splines_H(char * config_file)
{
  ifstream cf(config_file);
  int method; 
  //method = 2
  cf>>method;  
  cf>>_alphabet_size;
  cf>>_n;
  cf>>_order;
  cf>>_degree;
  cf>>_N;

  int nbM=_degree+1;
  int dimp=2*nbM;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));

  _tPi=_alphabet_size * int(pow(double(_alphabet_size),_order));
  _K=nbM*nbl*(nbc-1)*2*_N; 

  int c,i,j,m;
  int k,lo,ha; 
  int d = nbM-1;
     
  //Allocation of matrices table
  _TM= new double *** [_N+1];
  //First segment
  _TM[0] = new double ** [nbM];
  for(c=0;c<nbM;c++)
    {
      _TM[0][c] = new double * [nbl];
      _TM[0][c][0]= new double [nbl*nbc];
      for(i=1;i<nbl;i++)
	{
	  _TM[0][c][i] = _TM[0][c][i-1]+ nbc;
	}
    }
  //Last segment
  _TM[_N] = new double ** [nbM];
  for(c=0;c<nbM;c++)
    {
      _TM[_N][c] = new double * [nbl];
      _TM[_N][c][0]= new double [nbl*nbc];
      for(i=1;i<nbl;i++)
	{
	  _TM[_N][c][i] = _TM[_N][c][i-1]+ nbc;
	}
    }
  //Other segments
  for(m=1;m<_N;m++)
    {
      _TM[m] = new double ** [2*nbM];
      for(c=0;c<2*nbM;c++)
	{
	  _TM[m][c] = new double * [nbl];
	  _TM[m][c][0]= new double [nbl*nbc];
	  for(i=1;i<nbl;i++)
	    {
	      _TM[m][c][i] = _TM[m][c][i-1]+ nbc;
	    }
	}
    }

  //Reading of _TM
  for(c=0;c<nbM;c++)
    {
      for(i=0;i<nbl;i++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      cf>>_TM[0][c][i][j];
	    }
	}
    }

  for(m=1;m<_N;m++)
    {
      for(c=0;c<dimp;c++)
	{
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<nbc;j++)
		{
		  cf>>_TM[m][c][i][j];
		}
	    }
	}
    }
  for(c=0;c<nbM;c++)
    {
      for(i=0;i<nbl;i++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      cf>>_TM[_N][c][i][j];
	    }
	}
    }

  cf.close();
}


//====================================================================================
//====================================================================================


Splines_H::Splines_H(Splines_H & C) : Drifting_Markov(C)
{
  int c,i,j,m;

  _degree = C._degree;
  _K=C._K; 

  int nbM=_degree+1;
  int dimp=2*nbM;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order)); 

  //Allocation of matrices table
  _TM= new double *** [_N+1];
  //First segment
  _TM[0] = new double ** [nbM];
  for(c=0;c<nbM;c++)
    {
      _TM[0][c] = new double * [nbl];
      _TM[0][c][0]= new double [nbl*nbc];
      for(i=1;i<nbl;i++)
	{
	  _TM[0][c][i] = _TM[0][c][i-1]+ nbc;
	}
    }
  //Last segment
  _TM[_N] = new double ** [nbM];
  for(c=0;c<nbM;c++)
    {
      _TM[_N][c] = new double * [nbl];
      _TM[_N][c][0]= new double [nbl*nbc];
      for(i=1;i<nbl;i++)
	{
	  _TM[_N][c][i] = _TM[_N][c][i-1]+ nbc;
	}
    }
  //Other segments
  for(m=1;m<_N;m++)
    {
      _TM[m] = new double ** [dimp];
      for(c=0;c<dimp;c++)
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
  //First segment
  for(c=0;c<nbM;c++)
    {
      for(i=1;i<nbl;i++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      _TM[0][c][i][j] = C._TM[0][c][i][j];
	    }
	}
    }
  //Last segment
  for(c=0;c<nbM;c++)
    {
      for(i=1;i<nbl;i++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      _TM[_N][c][i][j] = C._TM[_N][c][i][j];
	    }
	}
    }
  //Other segments
  for(m=1;m<_N;m++)
    {
      for(c=0;c<dimp;c++)
	{
	  for(i=1;i<nbl;i++)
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

//Splines_H::~Splines_H(){}
Splines_H::~Splines_H()
{
  int c,m;
  int nbM=_degree+1;
  int dimp=2*nbM;

  //First and last segment
  for (c=0;c<nbM;c++)
    {
      delete[] _TM[0][c][0];
      delete[] _TM[0][c];
      delete[] _TM[_N][c][0];
      delete[] _TM[_N][c];
    }
  delete[] _TM[0]; 
  delete[] _TM[_N];
  
  //Others segments
  for(m=1;m<_N;m++)
    {
      for (c=0;c<dimp;c++)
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
int Splines_H::nb_param()
{
  return _K;
}

//###########################################################################################


//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
 
//Quadratic distance between this._TM and C._TM
int Splines_H::mean_distance(Splines_H & C)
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

  //First segment
  for(c=0;c<nbM;c++)
    {
      for(i=0;i<nbl;i++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      D1+=abs(_TM[0][c][i][j]-C._TM[0][c][i][j]);
	      D2+=pow(_TM[0][c][i][j]-C._TM[0][c][i][j],double(2));
	    }
	}
    }

  //Last segment
  for(c=0;c<nbM;c++)
    {
      for(i=0;i<nbl;i++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      D1+=abs(_TM[_N][c][i][j]-C._TM[_N][c][i][j]);
	      D2+=pow(_TM[_N][c][i][j]-C._TM[_N][c][i][j],double(2));
	    }
	}
    }

  //Others segments
  for(m=1;m<_N;m++)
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
  double ne = double(nbM*nbl*nbc);
  cout<<"   Sum             = "<<D1<<endl;
  cout<<"   Mean            = "<<D1/ne<<endl;
  cout<<"   Sum of squares  = "<<D2<<endl;
  cout<<"   Mean of squares = "<<D2/ne<<endl;
}
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


//###########################################################################################

//Pi[code] at position t 
//Begin at 0 and end at _tPi-1

double Splines_H::Pi(int t, int code)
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
  for(i=1;i<_N;i++)
    {
      tab[i]=(unsigned long)(i)*(unsigned long)(_n/_N)-1;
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
      if (nseg==0)
	{
	  sum=0;
	  for(j=0;j<nbc;j++)
	    { 
	      vect[j]=0; 
	      for(c=0;c<nbM;c++)
		{
		  vect[j]+=_TM[nseg][c][code/nbc][j]*pow(k,double(c));
		  vect[j]+=_TM[nseg+1][c][code/nbc][j]*pow(k,double(c));
		}	  
	      //Normalization
	      vect[j]=abs(vect[j]);
	      sum+=vect[j];
	    }
	}
      else 
	{
	  sum=0;
	  for(j=0;j<nbc;j++)
	    { 
	      vect[j]=0; 
	      for(c=0;c<nbM;c++)
		{
		  vect[j]+=_TM[nseg][c+nbM][code/nbc][j]*pow(k,double(c));
		  vect[j]+=_TM[nseg+1][c][code/nbc][j]*pow(k,double(c));
		}	  
	      //Normalization
	      vect[j]=abs(vect[j]);
	      sum+=vect[j];
	    }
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

double Splines_H::Pi(int t, int i, int j)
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
      if (nseg==0)
	{
	  sum=0;
	  for(l=0;l<nbc;l++)
	    { 
	      vect[l]=0; 
	      for(c=0;c<nbM;c++)
		{
		  vect[l]+=_TM[nseg][c][i][l]*pow(k,double(c));
		  vect[l]+=_TM[nseg+1][c][i][l]*pow(k,double(c));
		}	  
	      //Normalization
	      //vect[l]=abs(vect[l]);
	      //sum+=vect[l];
	    }
	}
      else 
	{
	  sum=0;
	  for(l=0;l<nbc;l++)
	    { 
	      vect[l]=0; 
	      for(c=0;c<nbM;c++)
		{
		  vect[l]+=_TM[nseg][c+nbM][i][l]*pow(k,double(c));
		  vect[l]+=_TM[nseg+1][c][i][l]*pow(k,double(c));
		}	  
	      //Normalization
	      //vect[l]=abs(vect[l]);
	      //sum+=vect[l];
	    }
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
int Splines_H::degree()
{
  return _degree;
}

//===========================================================================================

int Splines_H::config_file(ofstream& cf)
{
  int i,j,c,k,m,t;
  int nbM=_degree+1;
  int dimp= 2*nbM;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  int method=2;

  cf<<method<<endl;
  cf<<_alphabet_size<<endl;
  cf<<_n<<endl;
  cf<<_order<<endl;
  cf<<_degree<<endl;
  cf<<_N<<endl;
  cf<<endl;

  //First segment
  for(c=0;c<nbM;c++)
    {
      for(i=0;i<nbl;i++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      cf<<_TM[0][c][i][j]<<" ";
	    }
	  cf<<endl;
	}
      cf<<endl;
    }
  cf<<endl;

  //Other segments
  for(m=1;m<_N;m++)
    {
      for(c=0;c<dimp;c++)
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

  //Last segment
  for(c=0;c<nbM;c++)
    {
      for(i=0;i<nbl;i++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      cf<<_TM[_N][c][i][j]<<" ";
	    }
	  cf<<endl;
	}
      cf<<endl;
    }
  cf<<endl;

  return 1;
}

//###########################################################################################

//===========================================================================================

int Splines_H::printinfo(const Sequence & seq, ofstream& fr)
{
  int i;  
  int nbM=_degree+1;
  int dimp=2*nbM;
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
  fr<<"Sequence = "<<seq.tell_seq_name()<<endl;
  fr<<"Order    = "<<_order<<endl;
  fr<<"Degree   = "<<nbM-1<<endl;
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
  
  fr<<"Sequence length = "<<seq.tell_length()<<endl; 
  

  //First segment
  fr<<endl<<"Segment "<<0<<endl; 
  fr<<"=========="<<endl;
  for(c=0;c<nbM;c++)
    {
      fr<<endl<<"Matrix H_"<<c<<"+"<<endl; 
      fr<<"------------"<<endl;
      for(i=0;i<nbl;i++)
	{
	  verif=0;
	  for(j=0;j<nbc;j++)
	    {
	      fr<<_TM[0][c][i][j]<<" "; 
	      verif+=_TM[0][c][i][j];
	    }  
	  //fr<< "Total = "<<verif<<endl;
	  fr<<endl;
	}
      fr<<endl;
    }
  fr<<endl;
  //Others segments
  for(m=1;m<_N;m++)
    {
      fr<<endl<<"Segment "<<m<<endl; 
      fr<<"=========="<<endl;
      for(c=0;c<dimp;c++)
	{
	  int signe=c/nbM;
	  if (signe==0)
	    {
	      fr<<endl<<"Matrix H_"<<c<<"+"<<endl; 
	    }
	  else
	    {
	      fr<<endl<<"Matrix H_"<<c<<"-"<<endl; 
	    }
	  fr<<"------------"<<endl;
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
  //Last segment
  fr<<endl<<"Segment "<<_N<<endl; 
  fr<<"=========="<<endl;
  for(c=0;c<nbM;c++)
    {
      fr<<endl<<"Matrix H_"<<c<<"-"<<endl; 
      fr<<"------------"<<endl;
      for(i=0;i<nbl;i++)
	{
	  verif=0;
	  for(j=0;j<nbc;j++)
	    {
	      fr<<_TM[_N][c][i][j]<<" "; 
	      verif+=_TM[_N][c][i][j];
	    }  
	  //fr<< "Total = "<<verif<<endl;
	  fr<<endl;
	}
      fr<<endl;
    }
  fr<<endl;


  return 1;
}

//===========================================================================================


int Splines_H::printinfo(const Translator & alpha, ofstream& fr)
{
  int i;  
  int nbM=_degree+1;
  int dimp=2*nbM;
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


  //First segment
  fr<<endl<<"Segment "<<0<<endl; 
  fr<<"=========="<<endl;
  for(c=0;c<nbM;c++)
    {
      fr<<endl<<"Matrix H_"<<c<<"+"<<endl; 
      fr<<"------------"<<endl;
      for(i=0;i<nbl;i++)
	{
	  verif=0;
	  for(j=0;j<nbc;j++)
	    {
	      fr<<_TM[0][c][i][j]<<" "; 
	      verif+=_TM[0][c][i][j];
	    }  
	  //fr<< "Total = "<<verif<<endl;
	  fr<<endl;
	}
      fr<<endl;
    }
  fr<<endl;
  //Others segments
  for(m=1;m<_N;m++)
    {
      fr<<endl<<"Segment "<<m<<endl; 
      fr<<"=========="<<endl;
      for(c=0;c<dimp;c++)
	{
	  int signe=c/nbM;
	  if (signe==0)
	    {
	      fr<<endl<<"Matrix H_"<<c<<"+"<<endl; 
	    }
	  else
	    {
	      fr<<endl<<"Matrix H_"<<c<<"-"<<endl; 
	    }
	  fr<<"------------"<<endl;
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
  //Last segment
  fr<<endl<<"Segment "<<_N<<endl; 
  fr<<"=========="<<endl;
  for(c=0;c<nbM;c++)
    {
      fr<<endl<<"Matrix H_"<<c<<"-"<<endl; 
      fr<<"------------"<<endl;
      for(i=0;i<nbl;i++)
	{
	  verif=0;
	  for(j=0;j<nbc;j++)
	    {
	      fr<<_TM[_N][c][i][j]<<" "; 
	      verif+=_TM[_N][c][i][j];
	    }  
	  //fr<< "Total = "<<verif<<endl;
	  fr<<endl;
	}
      fr<<endl;
    }
  fr<<endl;

  return 1;
}

//====================================================================================

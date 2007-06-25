#include "Splines.h"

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

Splines::Splines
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
  _K=0;
 
  int dim=2;

  //Allocation of matrices table
  _TM= new double *** [_N+1];
  for(m=0;m<_N+1;m++)
    {
      _TM[m] = new double ** [dim];
      for(c=0;c<2;c++)
	{
	  _TM[m][c] = new double * [nbl];
	  _TM[m][c][0]= new double [nbl*nbc];
	  for(i=1;i<nbl;i++)
	    {
	      _TM[m][c][i] = _TM[m][c][i-1]+ nbc;
	    }
	}
    }

  double ***** M= new double **** [_N+1];
  for(m=0;m<_N+1;m++)
    {
      M[m] = new double *** [nbl];
      for(u=0;u<nbl;u++)
	{
	  M[m][u] = new double ** [nbc];
	  for(v=0;v<nbc;v++)
	    {
	      M[m][u][v]= new double * [dim];
	      M[m][u][v][0]= new double [dim*dim];
	      for(i=1;i<dim;i++)
		{
		  M[m][u][v][i] = M[m][u][v][i-1]+ dim;
		}
	      for(i=0;i<dim;i++)
		{
		  for(j=0;j<dim;j++)
		    {
		      M[m][u][v][i][j] = 0;
		    }
		}
	    }
	}
    }

  double **** B= new double *** [_N+1];
  for(m=0;m<_N+1;m++)
    {
      B[m] = new double ** [nbl];
      for(u=0;u<nbl;u++)
	{
	  B[m][u] = new double * [nbc];
	  B[m][u][0]= new double [nbc*dim];
	  for(v=1;v<nbc;v++)
	    {
	      B[m][u][v] = B[m][u][v-1]+ dim;
	    }
	  for(v=0;v<nbc;v++)
	    {
	      for(i=0;i<dim;i++)
		{
		  B[m][u][v][i] = 0;
		}
	    }
	}
    }

  int sizeM=5;

  double ***** sumM= new double **** [_N];
  for(m=0;m<_N;m++)
    {
      sumM[m] = new double *** [2];
      sumM[m][0]= new double ** [nbl];
      sumM[m][1]= new double ** [nbl];
      for(u=0;u<nbl;u++)
	{
	  sumM[m][0][u] = new double * [nbc];
	  sumM[m][0][u][0]= new double [nbc*sizeM];
	  sumM[m][1][u] = new double * [nbc];
	  sumM[m][1][u][0]= new double [nbc*sizeM];
	  for(v=1;v<nbc;v++)
	    {
	      sumM[m][0][u][v] = sumM[m][0][u][v-1]+ sizeM;
	      sumM[m][1][u][v] = sumM[m][1][u][v-1]+ sizeM;
	    }
	  for(v=0;v<nbc;v++)
	    {
	      for(i=0;i<sizeM;i++)
		{
		  sumM[m][0][u][v][i] = 0;
		  sumM[m][1][u][v][i] = 0;
		}
	    }
	}
    }

  int sizeB=3;

  double ***** sumB= new double **** [_N];
  for(m=0;m<_N;m++)
    {
      sumB[m] = new double *** [2];
      sumB[m][0]= new double ** [nbl];
      sumB[m][1]= new double ** [nbl];
      for(u=0;u<nbl;u++)
	{
	  sumB[m][0][u] = new double * [nbc];
	  sumB[m][0][u][0]= new double [nbc*sizeB];
	  sumB[m][1][u] = new double * [nbc];
	  sumB[m][1][u][0]= new double [nbc*sizeB];
	  for(v=1;v<nbc;v++)
	    {
	      sumB[m][0][u][v] = sumB[m][0][u][v-1]+ sizeB;
	      sumB[m][1][u][v] = sumB[m][1][u][v-1]+ sizeB;
	    }
	  for(v=0;v<nbc;v++)
	    {
	      for(i=0;i<sizeB;i++)
		{
		  sumB[m][0][u][v][i] = 0;
		  sumB[m][1][u][v][i] = 0;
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

  //Initialisation of sumM and sumB
  int ud=0;
  for(i=1;i<_order;i++)
    {
      ud+=int(pow(double(_alphabet_size),i));
    }  
  int uf=ud+int(pow(double(_alphabet_size),i));

  double td; 
  double pt;
  double talm,talp,al;
  //First segment
  for(t=_order;t<=mid[0];t++)
    { 
      td= double(t);
      talp=(td-double(tab[0]))/(double(tab[1])-double(tab[0]));
      for(u=ud;u<uf;u++)
	{
	  //Code of markovian past: 
	  //Example A={a,b} 
	  //Order 1: a=0, b=1; order 2: aa=2, ab=3, ba=4, bb=5; order 3:  aaa=6, etc...
	  //tell_code(t) gives code of t-order...t
	  if(u == seq.tell_code(t)/_alphabet_size-1)
	    {	   
	      for(v=0;v<nbc;v++)
		{
		  //tell_code(t) gives code of t
		  if(v==seq.tell_int(t))
		    { 		  
		      sumM[0][0][u-ud][v][0]+=amat(talp)*amat(talp);
		      sumM[0][0][u-ud][v][1]+=bmat(talp)*bmat(talp);
		      sumM[0][0][u-ud][v][2]+=amat(talp)*bmat(talp);
		      //sumM[0][0][u-ud][v][3];
		      //sumM[0][0][u-ud][v][4];

		      sumB[0][0][u-ud][v][0]+=amat(talp);
		      sumB[0][0][u-ud][v][1]+=bmat(talp);
		      //sumB[0][0][u-ud][v][2];		     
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
	  talm=(td-double(tab[k+1]))/(double(tab[k])-double(tab[k+1]));
	  
	  for(u=ud;u<uf;u++)
	    {
	      //Code of markovian past: 
	      //Example A={a,b} 
	      //Order 1: a=0, b=1; order 2: aa=2, ab=3, ba=4, bb=5; order 3:  aaa=6, etc...
	      //tell_code(t) gives code of t-order...t
	      if(u == seq.tell_code(t)/_alphabet_size-1)
		{
		  for(v=0;v<nbc;v++)
		    { 
		      //tell_code(t) gives code of t
		      if(v==seq.tell_int(t))
			{ 
			  sumM[k][1][u-ud][v][0]+=amat(talm)*amat(talm);
			  sumM[k][1][u-ud][v][1]+=bmat(talm)*bmat(talm);
			  sumM[k][1][u-ud][v][2]+=amat(talm)*bmat(talm);
			  //sumM[k][1][u-ud][v][3];
			  //sumM[k][1][u-ud][v][4];
			      
			  sumB[k][1][u-ud][v][0]+=amat(talm);
			  sumB[k][1][u-ud][v][1]+=bmat(talm);
			  //sumB[k][1][u-ud][v][2];						 
			}
		    }	    	     
		}
	    }
	}
      for(t=tab[k+1]+1;t<=mid[k+1];t++)
	{  
	  td= double(t);
	  talp=(td-double(tab[k+1]))/(double(tab[k+2])-double(tab[k+1]));
	  al=(double(tab[k+2]-double(tab[k+1])))/(double(tab[k])-double(tab[k+1]));

	  for(u=ud;u<uf;u++)
	    {
	      //Code of markovian past: 
	      //Example A={a,b} 
	      //Order 1: a=0, b=1; order 2: aa=2, ab=3, ba=4, bb=5; order 3:  aaa=6, etc...
	      //tell_code(t) gives code of t-order...t
	      if(u == seq.tell_code(t)/_alphabet_size-1)
		{
		  for(v=0;v<nbc;v++)
		    { 
		      //tell_code(t) gives code of t
		      if(v==seq.tell_int(t))
			{
			  sumM[k+1][0][u-ud][v][0]+=amat(talp)*amat(talp);
			  sumM[k+1][0][u-ud][v][1]+=bmat(talp)*bmat(talp);
			  sumM[k+1][0][u-ud][v][2]+=amat(talp)*bmat(talp);
			  sumM[k+1][0][u-ud][v][3]+=amat(talp)*bmat(talp)*al;
			  sumM[k+1][0][u-ud][v][4]+=bmat(talp)*bmat(talp)*al*al;
			      
			  sumB[k+1][0][u-ud][v][0]+=amat(talp);
			  sumB[k+1][0][u-ud][v][1]+=bmat(talp);
			  sumB[k+1][0][u-ud][v][2]+=bmat(talp)*al;			    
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
      talm=(td-double(tab[_N]))/(double(tab[_N-1])-double(tab[_N]));
      for(u=ud;u<uf;u++)
	{
	  //Code of markovian past: 
	  //Example A={a,b} 
	  //Order 1: a=0, b=1; order 2: aa=2, ab=3, ba=4, bb=5; order 3:  aaa=6, etc...
	  //tell_code(t) gives code of t-order...t
	  if(u == seq.tell_code(t)/_alphabet_size-1)
	    {
	      for(v=0;v<nbc;v++)
		{ 
		  //tell_code(t) gives code of t
		  if(v==seq.tell_int(t))
		    { 	
		      sumM[_N-1][1][u-ud][v][0]+=amat(talm)*amat(talm);
		      sumM[_N-1][1][u-ud][v][1]+=bmat(talm)*bmat(talm);
		      sumM[_N-1][1][u-ud][v][2]+=amat(talm)*bmat(talm);
		      //sumM[_N-1][1][u-ud][v][3];
		      //sumM[_N-1][1][u-ud][v][4];
			  
		      sumB[_N-1][1][u-ud][v][0]+=amat(talm);
		      sumB[_N-1][1][u-ud][v][1]+=bmat(talm);
		      //sumB[_N-1][1][u-ud][v][2];		
		    }
		}	    	     
	    }
	}
    }
  cout<<endl;

  //M and B
  //First segment
  for(u=0;u<nbl;u++)
    {
      for(v=0;v<nbc;v++)
	{
	  M[0][u][v][0][0] = sumM[0][0][u][v][0];
	  M[0][u][v][1][0] = sumM[0][0][u][v][2];
	  M[0][u][v][0][1] = sumM[0][0][u][v][2];
	  M[0][u][v][1][1] = sumM[0][0][u][v][1];	
	}
    }

  for(u=0;u<nbl;u++)
    {
      for(v=0;v<nbc;v++)
	{	
	  B[0][u][v][0] = sumB[0][0][u][v][0];
	  B[0][u][v][1] = sumB[0][0][u][v][1];	  
	}
    }

  //Other segments
  for(m=1;m<_N;m++)
    {
      al=(double(tab[m+1]-double(tab[m])))/(double(tab[m-1])-double(tab[m]));
      for(u=0;u<nbl;u++)
	{
	  for(v=0;v<nbc;v++)
	    {
	      M[m][u][v][0][0] = sumM[m-1][1][u][v][0]+ sumM[m][0][u][v][0];
	      M[m][u][v][1][0] = sumM[m-1][1][u][v][2]+ sumM[m][0][u][v][3];
	      M[m][u][v][0][1] = sumM[m-1][1][u][v][2]+ sumM[m][0][u][v][3];
	      M[m][u][v][1][1] = sumM[m-1][1][u][v][1]+ sumM[m][0][u][v][4]; 		
	    }
	}
    }

  for(m=1;m<_N;m++)
    {
      for(u=0;u<nbl;u++)
	{
	  for(v=0;v<nbc;v++)
	    {	     
	      B[m][u][v][0] = sumB[m-1][1][u][v][0]+ sumB[m][0][u][v][0];
	      B[m][u][v][1] = sumB[m-1][1][u][v][1]+ sumB[m][0][u][v][2];	  
	    }
	}
    }

  //Last segment       
  for(u=0;u<nbl;u++)
    {
      for(v=0;v<nbc;v++)
	{
	  M[_N][u][v][0][0] = sumM[_N-1][1][u][v][0];
	  M[_N][u][v][1][0] = sumM[_N-1][1][u][v][2];
	  M[_N][u][v][0][1] = sumM[_N-1][1][u][v][2];
	  M[_N][u][v][1][1] = sumM[_N-1][1][u][v][1];	
	}
    }

  for(u=0;u<nbl;u++)
    {
      for(v=0;v<nbc;v++)
	{	
	  B[_N][u][v][0] = sumB[_N-1][1][u][v][0];
	  B[_N][u][v][1] = sumB[_N-1][1][u][v][1];	  
	}
    }

  //+++++++++++++++++++++++++++++++++++++++++++++++
  //VERIF ....
     cout<<"M"<<endl;
     for(m=0;m<_N+1;m++)
       {
         cout<<"segment "<<m<<endl;
         for(u=0;u<nbl;u++)
   	{
   	  cout<<"passé "<<u<<endl;
   	  for(v=0;v<nbc;v++)
   	    {
   	      cout<<"présent "<<v<<endl;
   	      for(i=0;i<dim;i++)
   		{
   		  for(j=0;j<dim;j++)
   		    {
   		      cout<<M[m][u][v][i][j]<<" ";  
   		    }
   		  cout<<endl;
   		}
   	      cout<<endl;
   	    }
   	  cout<<endl;
   	}
         cout<<endl;
       }

    cout<<"B"<<endl;
    for(m=0;m<_N+1;m++)
      {
	cout<<"segment "<<m<<endl;
	for(u=0;u<nbl;u++)
	  {	
	    cout<<"passé "<<u<<endl;	  
	    for(v=0;v<nbc;v++)
	      {
		cout<<"présent "<<v<<endl;
		for(i=0;i<dim;i++)
		  {
		    cout<<B[m][u][v][i]<<" ";
		  }
		cout<<endl;
	      }
	    cout<<endl;
	  }
	cout<<endl;
      }
  
    cout<<"sumM"<<endl;
    for(m=0;m<_N;m++)
      {
	cout<<"segment "<<m<<endl;
	for(u=0;u<nbl;u++)
	  {
	    cout<<"passé "<<u<<endl;	  
	    for(v=0;v<nbc;v++)
	      {
		cout<<"présent "<<v<<endl;
		for(i=0;i<sizeM;i++)
		  {
		    cout<<sumM[m][0][u][v][i]<<" ";		  
		  }
		cout<<endl;
		for(i=0;i<sizeM;i++)
		  {
		    cout<<sumM[m][1][u][v][i]<<" ";
		  }
		cout<<endl;
	      }
	    cout<<endl;	
	  }
	cout<<endl; 
      }

     cout<<"sumB"<<endl;
     for(m=0;m<_N;m++)
       {
         cout<<"segment "<<m<<endl;
         for(u=0;u<nbl;u++)
	   {
	     cout<<"passé "<<u<<endl;	  
	     for(v=0;v<nbc;v++)
	       {
		 cout<<"présent "<<v<<endl;
		 for(i=0;i<sizeB;i++)
		   {
		     cout<<sumB[m][0][u][v][i]<<" ";		  
		   }
		 cout<<endl;
		 for(i=0;i<sizeB;i++)
		   {
		     cout<<sumB[m][1][u][v][i]<<" ";
		   }
		 cout<<endl;
	       }
	     cout<<endl;
	   }
         cout<<endl;
       }

  //END VERIF....
  //+++++++++++++++++++++++++++++++++++++++++++++++







  //Solve the system
  //----------------
 
  int NN=dim;
  int nrhs=1;
  int lda=dim;
  int ldb=dim;
  int info;
  int * ipiv = new int[NN];
  for(m=0;m<_N+1;m++)
    {
      for(u=0;u<nbl;u++)
	{
	  for(v=0;v<nbc;v++)
	    {
	      dgesv_( NN, nrhs, M[m][u][v][0], lda, ipiv, B[m][u][v], ldb, info );	       
	    }
	}
    }
  delete[] ipiv;  
  
  //+++++++++++++++++++++++++++++++++++++++++++++++
  //VERIF.
  cout<<"B RESULTAT"<<endl;
  for(m=0;m<_N+1;m++)
    {
      cout<<"segment "<<m<<endl;
      for(u=0;u<nbl;u++)
   	{	
   	  cout<<"passé "<<u<<endl;	  
   	  for(v=0;v<nbc;v++)
   	    {
   	      cout<<"présent "<<v<<endl;
   	      for(i=0;i<dim;i++)
   		{
   		  cout<<B[m][u][v][i]<<" ";
   		}
   	      cout<<endl;
   	    }
   	  cout<<endl;
   	}
      cout<<endl;
    }
  //END VERIF....
  //+++++++++++++++++++++++++++++++++++++++++++++++


  for(m=0;m<_N+1;m++)
    {
      for(c=0;c<dim;c++)
	{
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<nbc;j++)
		{
		  _TM[m][c][i][j] = B[m][i][j][c];
		}
	    }
	}
    }


  if(VERBOSE)
    {
      cout<<endl<<"TM="<<endl;

      for(m=0;m<_N+1;m++)
	{
	  for (c=0;c<dim;c++)
	    {
	      for(u=0;u<nbl;u++)
		{
		  for(v=0;v<nbc;v++)
		    {
		      cout<<_TM[m][c][u][v]<<" ";
		    }
		  cout<<endl;
		}
	      cout<<endl;
	    }
	  cout<<endl;
	}
      cout<<endl;
    }




  //======= DELETE =======
  for(m=0;m<_N+1;m++)
    {
      for(u=0;u<nbl;u++)
	{
	  for(v=0;v<nbc;v++)
	    {
	      delete[] M[m][u][v][0];
	      delete[] M[m][u][v];	    
	    }
	  delete[] M[m][u];
	}


      delete[] M[m];
    }
  delete[] M;

  for(m=0;m<_N+1;m++)
    {
      for(u=0;u<nbl;u++)
	{
	  delete[] B[m][u][0];
	  delete[] B[m][u];
	}
      delete[] B[m];
    }
  delete[] B;

  for(m=0;m<_N;m++)
    {
      for(u=0;u<nbl;u++)
	{

	  delete[] sumM[m][0][u][0];
	  delete[] sumM[m][0][u];
	  delete[] sumM[m][1][u][0];
	  delete[] sumM[m][1][u];	  
	}
      delete[] sumM[m][0];
      delete[] sumM[m][1];
      delete[] sumM[m];
    }
  delete[] sumM;

  for(m=0;m<_N;m++)
    {
      for(u=0;u<nbl;u++)
	{

	  delete[] sumB[m][0][u][0];
	  delete[] sumB[m][0][u];
	  delete[] sumB[m][1][u][0];
	  delete[] sumB[m][1][u];	  
	}
      delete[] sumB[m][0];
      delete[] sumB[m][1];
      delete[] sumB[m];
    }
  delete[] sumB;
  
  delete[] tab;
  delete[] mid;
}

//###################################################################################

//Mean Pi_t

// Memory allocation and initialization of private members except:
// 1) Matrices table _TM
// 2) Coefficients table
// ie Pi_t!!! 

Splines::Splines
(const SequenceSet & seqset, int N)
: Drifting_Markov(seqset)
{
 //Initialization of private members
  _degree=3;
  _N=N; 
  int nbM=_degree+1;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  int i,j,k,c,m,u,v,t;
  _K=0; 

  //Allocation of matrices table
  _TM= new double *** [_N+1];
  for(m=0;m<_N+1;m++)
    {
      _TM[m] = new double ** [2];
      for(c=0;c<2;c++)
	{
	  _TM[m][c] = new double * [nbl];
	  _TM[m][c][0]= new double [nbl*nbc];
	  for(i=1;i<nbl;i++)
	    {
	      _TM[m][c][i] = _TM[m][c][i-1]+ nbc;
	    }
	}
    }

  int ns;
  int nbs=seqset.tell_nb_sequence(); 
  int d = _degree;
  

  //Allocation of matrices table
  double **** TM = new double *** [_N+1];  
  for(m=0;m<_N+1;m++)
    {
      TM[m] = new double ** [2];
      for(c=0;c<2;c++)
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
  for(m=0;m<_N+1;m++)
    {
      for(c=0;c<2;c++)
	{
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<nbc;j++)
		{
		  _TM[m][c][i][j] = 0;
		}
	    }
	}
    }


  int dim=2;

  double ***** M= new double **** [_N+1];
  for(m=0;m<_N+1;m++)
    {
      M[m] = new double *** [nbl];
      for(u=0;u<nbl;u++)
	{
	  M[m][u] = new double ** [nbc];
	  for(v=0;v<nbc;v++)
	    {
	      M[m][u][v]= new double * [dim];
	      M[m][u][v][0]= new double [dim*dim];
	      for(i=1;i<dim;i++)
		{
		  M[m][u][v][i] = M[m][u][v][i-1]+ dim;
		}
	      for(i=0;i<dim;i++)
		{
		  for(j=0;j<dim;j++)
		    {
		      M[m][u][v][i][j] = 0;
		    }
		}
	    }
	}
    }

  double **** B= new double *** [_N+1];
  for(m=0;m<_N+1;m++)
    {
      B[m] = new double ** [nbl];
      for(u=0;u<nbl;u++)
	{
	  B[m][u] = new double * [nbc];
	  B[m][u][0]= new double [nbc*dim];
	  for(v=1;v<nbc;v++)
	    {
	      B[m][u][v] = B[m][u][v-1]+ dim;
	    }
	  for(v=0;v<nbc;v++)
	    {
	      for(i=0;i<dim;i++)
		{
		  B[m][u][v][i] = 0;
		}
	    }
	}
    }

  int sizeM=5;

  double ***** sumM= new double **** [_N];
  for(m=0;m<_N;m++)
    {
      sumM[m] = new double *** [2];
      sumM[m][0]= new double ** [nbl];
      sumM[m][1]= new double ** [nbl];
      for(u=0;u<nbl;u++)
	{
	  sumM[m][0][u] = new double * [nbc];
	  sumM[m][0][u][0]= new double [nbc*sizeM];
	  sumM[m][1][u] = new double * [nbc];
	  sumM[m][1][u][0]= new double [nbc*sizeM];
	  for(v=1;v<nbc;v++)
	    {
	      sumM[m][0][u][v] = sumM[m][0][u][v-1]+ sizeM;
	      sumM[m][1][u][v] = sumM[m][1][u][v-1]+ sizeM;
	    }
	  for(v=0;v<nbc;v++)
	    {
	      for(i=0;i<sizeM;i++)
		{
		  sumM[m][0][u][v][i] = 0;
		  sumM[m][1][u][v][i] = 0;
		}
	    }
	}
    }

  int sizeB=3;

  double ***** sumB= new double **** [_N];
  for(m=0;m<_N;m++)
    {
      sumB[m] = new double *** [2];
      sumB[m][0]= new double ** [nbl];
      sumB[m][1]= new double ** [nbl];
      for(u=0;u<nbl;u++)
	{
	  sumB[m][0][u] = new double * [nbc];
	  sumB[m][0][u][0]= new double [nbc*sizeB];
	  sumB[m][1][u] = new double * [nbc];
	  sumB[m][1][u][0]= new double [nbc*sizeB];
	  for(v=1;v<nbc;v++)
	    {
	      sumB[m][0][u][v] = sumB[m][0][u][v-1]+ sizeB;
	      sumB[m][1][u][v] = sumB[m][1][u][v-1]+ sizeB;
	    }
	  for(v=0;v<nbc;v++)
	    {
	      for(i=0;i<sizeB;i++)
		{
		  sumB[m][0][u][v][i] = 0;
		  sumB[m][1][u][v][i] = 0;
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

  //Initialisation of sumM and sumB
  int ud=0;
  for(i=1;i<_order;i++)
    {
      ud+=int(pow(double(_alphabet_size),i));
    }  
  int uf=ud+int(pow(double(_alphabet_size),i));

  double td; 
  double pt;
  double talm,talp,al;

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

      for(m=0;m<_N+1;m++)
	{
	  for(u=0;u<nbl;u++)
	    {
	      for(v=0;v<nbc;v++)
		{
		  for(i=0;i<dim;i++)
		    {
		      B[m][u][v][i] = 0;
		      for(j=0;j<dim;j++)
			{
			  M[m][u][v][i][j] = 0;
			}
		    }
		}
	    }
	}

      for(m=0;m<_N;m++)
	{
	  for(u=0;u<nbl;u++)
	    {
	      for(v=0;v<nbc;v++)
		{
		  for(i=0;i<sizeM;i++)
		    {
		      sumM[m][0][u][v][i] = 0;
		      sumM[m][1][u][v][i] = 0;
		    }
		  for(i=0;i<sizeB;i++)
		    {
		      sumB[m][0][u][v][i] = 0;
		      sumB[m][1][u][v][i] = 0;
		    }
		}
	    }
	}

  
      //First segment
      for(t=_order;t<=mid[0];t++)
	{ 
	  td= double(t);
	  talp=(td-double(tab[0]))/(double(tab[1])-double(tab[0]));
	  for(u=ud;u<uf;u++)
	    {
	      //Code of markovian past: 
	      //Example A={a,b} 
	      //Order 1: a=0, b=1; order 2: aa=2, ab=3, ba=4, bb=5; order 3:  aaa=6, etc...
	      //tell_code(t) gives code of t-order...t
	      if(u == seqset(ns).tell_code(t)/_alphabet_size-1)
		{	   
		  for(v=0;v<nbc;v++)
		    {
		      //tell_code(t) gives code of t
		      if(v==seqset(ns).tell_int(t))
			{ 		  
			  sumM[0][0][u-ud][v][0]+=amat(talp)*amat(talp);
			  sumM[0][0][u-ud][v][1]+=bmat(talp)*bmat(talp);
			  sumM[0][0][u-ud][v][2]+=amat(talp)*bmat(talp);
			  //sumM[0][0][u-ud][v][3];
			  //sumM[0][0][u-ud][v][4];

			  sumB[0][0][u-ud][v][0]+=amat(talp);
			  sumB[0][0][u-ud][v][1]+=bmat(talp);
			  //sumB[0][0][u-ud][v][2];		     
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
	      talm=(td-double(tab[k+1]))/(double(tab[k])-double(tab[k+1]));
	      
	      for(u=ud;u<uf;u++)
		{
		  //Code of markovian past: 
		  //Example A={a,b} 
		  //Order 1: a=0, b=1; order 2: aa=2, ab=3, ba=4, bb=5; order 3:  aaa=6, etc...
		  //tell_code(t) gives code of t-order...t
		  if(u == seqset(ns).tell_code(t)/_alphabet_size-1)
		    {
		      for(v=0;v<nbc;v++)
			{ 
			  //tell_code(t) gives code of t
			  if(v==seqset(ns).tell_int(t))
			    { 
			      sumM[k][1][u-ud][v][0]+=amat(talm)*amat(talm);
			      sumM[k][1][u-ud][v][1]+=bmat(talm)*bmat(talm);
			      sumM[k][1][u-ud][v][2]+=amat(talm)*bmat(talm);
			      //sumM[k][1][u-ud][v][3];
			      //sumM[k][1][u-ud][v][4];
			      
			      sumB[k][1][u-ud][v][0]+=amat(talm);
			      sumB[k][1][u-ud][v][1]+=bmat(talm);
			      //sumB[k][1][u-ud][v][2];						 
			    }
			}	    	     
		    }
		}
	    }
	  for(t=tab[k+1]+1;t<=mid[k+1];t++)
	    {  
	      td= double(t);
	      talp=(td-double(tab[k+1]))/(double(tab[k+2])-double(tab[k+1]));
	      al=(double(tab[k+2]-double(tab[k+1])))/(double(tab[k])-double(tab[k+1]));

	      for(u=ud;u<uf;u++)
		{
		  //Code of markovian past: 
		  //Example A={a,b} 
		  //Order 1: a=0, b=1; order 2: aa=2, ab=3, ba=4, bb=5; order 3:  aaa=6, etc...
		  //tell_code(t) gives code of t-order...t
		  if(u == seqset(ns).tell_code(t)/_alphabet_size-1)
		    {
		      for(v=0;v<nbc;v++)
			{ 
			  //tell_code(t) gives code of t
			  if(v==seqset(ns).tell_int(t))
			    {
			      sumM[k+1][0][u-ud][v][0]+=amat(talp)*amat(talp);
			      sumM[k+1][0][u-ud][v][1]+=bmat(talp)*bmat(talp);
			      sumM[k+1][0][u-ud][v][2]+=amat(talp)*bmat(talp);
			      sumM[k+1][0][u-ud][v][3]+=amat(talp)*bmat(talp)*al;
			      sumM[k+1][0][u-ud][v][4]+=bmat(talp)*bmat(talp)*al*al;
			      
			      sumB[k+1][0][u-ud][v][0]+=amat(talp);
			      sumB[k+1][0][u-ud][v][1]+=bmat(talp);
			      sumB[k+1][0][u-ud][v][2]+=bmat(talp)*al;			    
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
	  talm=(td-double(tab[_N]))/(double(tab[_N-1])-double(tab[_N]));

	  for(u=ud;u<uf;u++)
	    {
	      //Code of markovian past: 
	      //Example A={a,b} 
	      //Order 1: a=0, b=1; order 2: aa=2, ab=3, ba=4, bb=5; order 3:  aaa=6, etc...
	      //tell_code(t) gives code of t-order...t
	      if(u == seqset(ns).tell_code(t)/_alphabet_size-1)
		{
		  for(v=0;v<nbc;v++)
		    { 
		      //tell_code(t) gives code of t
		      if(v==seqset(ns).tell_int(t))
			{ 	
			  sumM[_N-1][1][u-ud][v][0]+=amat(talm)*amat(talm);
			  sumM[_N-1][1][u-ud][v][1]+=bmat(talm)*bmat(talm);
			  sumM[_N-1][1][u-ud][v][2]+=amat(talm)*bmat(talm);
			  //sumM[_N-1][1][u-ud][v][3];
			  //sumM[_N-1][1][u-ud][v][4];
			  
			  sumB[_N-1][1][u-ud][v][0]+=amat(talm);
			  sumB[_N-1][1][u-ud][v][1]+=bmat(talm);
			  //sumB[_N-1][1][u-ud][v][2];		
			}
		    }	    	     
		}
	    }
	}


      //M and B
      //First segment
      for(u=0;u<nbl;u++)
	{
	  for(v=0;v<nbc;v++)
	    {
	      M[0][u][v][0][0] = sumM[0][0][u][v][0];
	      M[0][u][v][1][0] = sumM[0][0][u][v][2];
	      M[0][u][v][0][1] = sumM[0][0][u][v][2];
	      M[0][u][v][1][1] = sumM[0][0][u][v][1];	
	    }
	}

      for(u=0;u<nbl;u++)
	{
	  for(v=0;v<nbc;v++)
	    {	
	      B[0][u][v][0] = sumB[0][0][u][v][0];
	      B[0][u][v][1] = sumB[0][0][u][v][1];	  
	    }
	}

      //Other segments
      for(m=1;m<_N;m++)
	{
	  al=(double(tab[m+1]-double(tab[m])))/(double(tab[m-1])-double(tab[m]));
	  for(u=0;u<nbl;u++)
	    {
	      for(v=0;v<nbc;v++)
		{
		  M[m][u][v][0][0] = sumM[m-1][1][u][v][0]+ sumM[m][0][u][v][0];
		  M[m][u][v][1][0] = sumM[m-1][1][u][v][2]+ sumM[m][0][u][v][3];
		  M[m][u][v][0][1] = sumM[m-1][1][u][v][2]+ sumM[m][0][u][v][2];
		  M[m][u][v][1][1] = sumM[m-1][1][u][v][1]+ sumM[m][0][u][v][4]; 		
		}
	    }
	}

      for(m=1;m<_N;m++)
	{
	  for(u=0;u<nbl;u++)
	    {
	      for(v=0;v<nbc;v++)
		{	     
		  B[m][u][v][0] = sumB[m-1][1][u][v][0]+ sumB[m][0][u][v][0];
		  B[m][u][v][1] = sumB[m-1][1][u][v][1]+ sumB[m][0][u][v][2];	  
		}
	    }
	}

      //Last segment       
      for(u=0;u<nbl;u++)
	{
	  for(v=0;v<nbc;v++)
	    {
	      M[_N][u][v][0][0] = sumM[_N-1][1][u][v][0];
	      M[_N][u][v][1][0] = sumM[_N-1][1][u][v][2];
	      M[_N][u][v][0][1] = sumM[_N-1][1][u][v][2];
	      M[_N][u][v][1][1] = sumM[_N-1][1][u][v][1];	
	    }
	}

      for(u=0;u<nbl;u++)
	{
	  for(v=0;v<nbc;v++)
	    {	
	      B[_N][u][v][0] = sumB[_N-1][1][u][v][0];
	      B[_N][u][v][1] = sumB[_N-1][1][u][v][1];	  
	    }
	}

      //Solve the system
      //----------------
      int NN=dim;
      int nrhs=1;
      int lda=dim;
      int ldb=dim;
      int info;
      int * ipiv = new int[NN];
      for(m=0;m<_N+1;m++)
	{
	  for(u=0;u<nbl;u++)
	    {
	      for(v=0;v<nbc;v++)
		{
		  dgesv_( NN, nrhs, M[m][u][v][0], lda, ipiv, B[m][u][v], ldb, info );
		}
	    }
	}
      delete[] ipiv;  
      

      //Solution of the system
      //----------------------  
      for(m=0;m<_N+1;m++)
	{
	  for (c=0;c<2;c++)
	    {
	      for(u=0;u<nbl;u++)
		{
		  for(v=0;v<nbc;v++)
		    {
		      TM[m][c][u][v]=B[m][u][v][c];
		      _TM[m][c][u][v]+=TM[m][c][u][v];
	
		    }
		}
	    }
	}
    }
  //***********************************
  //***********************************
  //  Fin  de Boucle sur les séquences
  //***********************************
  //***********************************
  
  //Divide _TM by the number of sequences
   
  for(m=0;m<_N+1;m++)
    {
      for (c=0;c<2;c++)
	{
	  for(u=0;u<nbl;u++)
	    {
	      for(v=0;v<nbc;v++)
		{
		  _TM[m][c][u][v]=_TM[m][c][u][v]/double(nbs);
		}
	    }
	}
    }



  if(VERBOSE)
    {
      cout<<endl<<"TM="<<endl;

      for(m=0;m<_N+1;m++)
	{
	  for (c=0;c<2;c++)
	    {
	      for(u=0;u<nbl;u++)
		{
		  for(v=0;v<nbc;v++)
		    {
		      cout<<_TM[m][c][u][v]<<" ";
		    }
		  cout<<endl;
		}
	      cout<<endl;
	    }
	  cout<<endl;
	}
      cout<<endl;
    }



  //======= DELETE =======
  for(m=0;m<_N+1;m++)
    {
      for(u=0;u<nbl;u++)
	{
	  for(v=0;v<nbc;v++)
	    {
	      delete[] M[m][u][v][0];
	      delete[] M[m][u][v];	    
	    }
	  delete[] M[m][u];
	}


      delete[] M[m];
    }
  delete[] M;

  for(m=0;m<_N+1;m++)
    {
      for(u=0;u<nbl;u++)
	{
	  delete[] B[m][u][0];
	  delete[] B[m][u];
	}
      delete[] B[m];
    }
  delete[] B;

  for(m=0;m<_N;m++)
    {
      for(u=0;u<nbl;u++)
	{

	  delete[] sumM[m][0][u][0];
	  delete[] sumM[m][0][u];
	  delete[] sumM[m][1][u][0];
	  delete[] sumM[m][1][u];	  
	}
      delete[] sumM[m][0];
      delete[] sumM[m][1];
      delete[] sumM[m];
    }
  delete[] sumM;

  for(m=0;m<_N;m++)
    {
      for(u=0;u<nbl;u++)
	{

	  delete[] sumB[m][0][u][0];
	  delete[] sumB[m][0][u];
	  delete[] sumB[m][1][u][0];
	  delete[] sumB[m][1][u];	  
	}
      delete[] sumB[m][0];
      delete[] sumB[m][1];
      delete[] sumB[m];
    }
  delete[] sumB;
  
  delete[] tab;
  delete[] mid;

  for(m=0;m<_N+1;m++)
    {
      for (c=0;c<2;c++)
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

Splines::Splines(char * config_file)
{
  ifstream cf(config_file);
  int method;
  //method = 3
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
  _TM= new double *** [_N+1];
  for(m=0;m<_N+1;m++)
    {
      _TM[m] = new double ** [2];
      for(c=0;c<2;c++)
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
  for(m=0;m<_N+1;m++)
    {
      for(c=0; c<2; c++)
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
  cf.close();
}


//====================================================================================
//====================================================================================


Splines::Splines(Splines & C) : Drifting_Markov(C)
{
  int c,i,j,m;

  _degree = C._degree;
  _K=C._K; 

  int nbM=_degree+1;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order)); 

  //Allocation of matrices table
  _TM= new double *** [_N+1];
  for(m=0;m<_N+1;m++)
    {
      _TM[m] = new double ** [2];
      for(c=0;c<2;c++)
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
  for(m=0;m<_N+1;m++)
    {
      for(c=0; c<2; c++)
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

//Splines::~Splines(){}
Splines::~Splines()
{
  int c,m;
  int nbM=_degree+1;

  for(m=0;m<_N+1;m++)
    {
      for (c=0;c<2;c++)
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
int Splines::nb_param()
{
  return _K;
}

//###########################################################################################


//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
 
//Quadratic distance between this._TM and C._TM
int Splines::mean_distance(Splines & C)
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
  for(m=0;m<_N+1;m++)
    {
      for(c=0;c<2;c++)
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

double Splines::Pi(int t, int code)
{
  double Pi_t;
  int i,j;
  int nbM=_degree+1;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));

  double tal0,tal1,al;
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
 
  int nseg=t/(_n/_N);
  if(nseg==_N)
    {
      nseg=nseg-1;
    }

  if ((code>_tPi)||(t>_n-1))
    {
      cout<<"Error: code not correct or t not correct"<<endl;
      delete[] tab;
      return 0;
    }
  else
    { 
      double * vect = new double [nbc];
      double sum;
      double td = double(t);

      if (nseg==0)
	{ 
	  tal0=(td-double(tab[nseg]))/(double(tab[nseg+1])-double(tab[nseg]));
	  tal1=(td-double(tab[nseg+1]))/(double(tab[nseg])-double(tab[nseg+1]));
	  sum=0;
	  for(j=0;j<nbc;j++)
	    { 
	      vect[j]=0; 	     
	      //h_0^+
	      vect[j]+=_TM[nseg][0][code/nbc][j]*amat(tal0);
	      vect[j]+=_TM[nseg][1][code/nbc][j]*bmat(tal0);
	      //h_1^-
	      vect[j]+=_TM[nseg+1][0][code/nbc][j]*amat(tal1);
	      vect[j]+=_TM[nseg+1][1][code/nbc][j]*bmat(tal1);		  

	      //Normalization
	      //vect[j]=abs(vect[j]);
	      //sum+=vect[j];
	    }
	}  
      else
	{   
	  if (nseg==_N-1)
	    {
	      tal0=(td-double(tab[nseg]))/(double(tab[nseg+1])-double(tab[nseg]));
	      tal1=(td-double(tab[nseg+1]))/(double(tab[nseg])-double(tab[nseg+1]));
	      al=(double(tab[nseg+1]-double(tab[nseg])))/(double(tab[nseg-1])-double(tab[nseg]));
	      sum=0;
	      for(j=0;j<nbc;j++)
		{ 
		  vect[j]=0; 	     
		  //h_0^+
		  vect[j]+=_TM[nseg][0][code/nbc][j]*amat(tal0);
		  vect[j]+=_TM[nseg][1][code/nbc][j]*bmat(tal0) * al;
		  //h_1^-
		  vect[j]+=_TM[nseg+1][0][code/nbc][j]*amat(tal1);
		  vect[j]+=_TM[nseg+1][1][code/nbc][j]*bmat(tal1);		  
		  
		  //Normalization
		  //vect[l]=abs(vect[l]);
		  //sum+=vect[l];
		}
	    }    
	  else 
	    { 
	      tal0=(td-double(tab[nseg]))/(double(tab[nseg+1])-double(tab[nseg]));
	      tal1=(td-double(tab[nseg+1]))/(double(tab[nseg])-double(tab[nseg+1]));
	      al=(double(tab[nseg+1]-double(tab[nseg])))/(double(tab[nseg-1])-double(tab[nseg]));
	      sum=0;
	      for(j=0;j<nbc;j++)
		{ 
		  vect[j]=0; 
		  //h_k^+
		  vect[j]+=_TM[nseg][0][code/nbc][j]*amat(tal0);
		  vect[j]+=_TM[nseg][1][code/nbc][j]*bmat(tal0) * al;
		  //h_k+1^-		  
		  vect[j]+=_TM[nseg+1][0][code/nbc][j]*amat(tal1);
		  vect[j]+=_TM[nseg+1][1][code/nbc][j]*bmat(tal1);
	      
		  //Normalization
		  //vect[j]=abs(vect[j]);
		  //sum+=vect[j];
		}
	    }
	}
	 
      for(j=0;j<nbc;j++)
	{
	  //vect[j]=vect[j]/sum;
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

double Splines::Pi(int t, int i, int j)
{
  double Pi_t;
  int l;
  int nbM=_degree+1;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));

  double tal0,tal1,al;
  //Sequence cut at tab[i]
  //Warning:
  //segment 1={tab[0],tab[1]}, 
  //segment 2={tab[1]+1,tab[2]}, 
  //segment N={tab[N-1]+1,tab[N]}.
  unsigned long * tab= new unsigned long [_N+1];
  tab[0]=0;
  for(l=1;l<_N;l++)
    {
      tab[l]=(unsigned long)(l)*(unsigned long)(_n/_N)-1;
    }
  tab[_N]=_n-1;

  int nseg=t/(_n/_N);
  if(nseg==_N)
    {
      nseg=nseg-1;
    }
  if ((i<0)||(j<0)||(i>=nbl)||(j>=nbc)||(t>_n-1))
     {
      cout<<"Error: (i,j) not correct or t not correct"<<endl;
      delete[] tab;
      return 0;
    }
   else
    { 
      double * vect = new double [nbc];
      double sum;
      double td = double(t);

      if (nseg==0)
	{
	  tal0=(td-double(tab[nseg]))/(double(tab[nseg+1])-double(tab[nseg]));
	  tal1=(td-double(tab[nseg+1]))/(double(tab[nseg])-double(tab[nseg+1]));
	  sum=0;
	  for(l=0;l<nbc;l++)
	    { 
	      vect[l]=0; 	     
	      //h_0^+
	      vect[l]+=_TM[nseg][0][i][l]*amat(tal0);
	      vect[l]+=_TM[nseg][1][i][l]*bmat(tal0);
	      //h_1^-
	      vect[l]+=_TM[nseg+1][0][i][l]*amat(tal1);
	      vect[l]+=_TM[nseg+1][1][i][l]*bmat(tal1);		  
	      
	      //Normalization
	      //vect[l]=abs(vect[l]);
	      //sum+=vect[l];
	    }
	}
      else
	{   
	  if (nseg==_N-1)
	    {
	      tal0=(td-double(tab[nseg]))/(double(tab[nseg+1])-double(tab[nseg]));
	      tal1=(td-double(tab[nseg+1]))/(double(tab[nseg])-double(tab[nseg+1]));
	      al=(double(tab[nseg+1]-double(tab[nseg])))/(double(tab[nseg-1])-double(tab[nseg]));
	      sum=0;
	      for(l=0;l<nbc;l++)
		{ 
		  vect[l]=0; 	     
		  //h_N-1^+
		  vect[l]+=_TM[nseg][0][i][l]*amat(tal0);
		  vect[l]+=_TM[nseg][1][i][l]*bmat(tal0) * al;
		  //h_N^-
		  vect[l]+=_TM[nseg+1][0][i][l]*amat(tal1);
		  vect[l]+=_TM[nseg+1][1][i][l]*bmat(tal1);		  
		  
		  //Normalization
		  //vect[l]=abs(vect[l]);
		  //sum+=vect[l];
		}
	    }    
	  else 
	    {
	      tal0=(td-double(tab[nseg]))/(double(tab[nseg+1])-double(tab[nseg]));
	      tal1=(td-double(tab[nseg+1]))/(double(tab[nseg])-double(tab[nseg+1]));
	      al=(double(tab[nseg+1]-double(tab[nseg])))/(double(tab[nseg-1])-double(tab[nseg]));
	      sum=0;
	      for(l=0;l<nbc;l++)
		{ 
		  vect[l]=0; 	     
		  //h_k^+
		  vect[l]+=_TM[nseg][0][i][l]*amat(tal0);
		  vect[l]+=_TM[nseg][1][i][l]*bmat(tal0) * al;
		  //h_k+1^-		  
		  vect[l]+=_TM[nseg+1][0][i][l]*amat(tal1);
		  vect[l]+=_TM[nseg+1][1][i][l]*bmat(tal1);
	      
		  //Normalization
		  //vect[l]=abs(vect[l]);
		  //sum+=vect[l];
		}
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
int Splines::degree()
{
  return _degree;
}

//===========================================================================================

int Splines::config_file(ofstream& cf)
{
  int c,i,j,k,m,t;
  int nbM=_degree+1;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  int method = 3;
  
  cf<<method<<endl;
  cf<<_alphabet_size<<endl;
  cf<<_n<<endl;
  cf<<_order<<endl;
  cf<<_degree<<endl;
  cf<<_N<<endl;
  cf<<endl;

  for(m=0;m<_N+1;m++)
    {
      for(c=0; c<2; c++)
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
  cf<<endl;

  return 1;
}

//###########################################################################################

//===========================================================================================

int Splines::printinfo(const Sequence & seq, ofstream& fr)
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

  for(m=0;m<_N+1;m++)
    {
      fr<<endl<<"Segment "<<m<<endl; 
      fr<<"=========="<<endl;
      for(c=0;c<2;c++)
	{
	  if (c==0)
	    {
	      fr<<endl<<"Matrix A_"<<m<<endl; 
	    }
	  else
	    {
	      fr<<endl<<"Matrix B_"<<m<<endl; 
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
  return 1;
}

//===========================================================================================


int Splines::printinfo(const Translator & alpha, ofstream& fr)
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

  for(m=0;m<_N+1;m++)
    {
      fr<<endl<<"Segment "<<m<<endl; 
      fr<<"=========="<<endl;
      for(c=0;c<2;c++)
	{
	  if (c==0)
	    {
	      fr<<endl<<"Matrix A_"<<m<<endl; 
	    }
	  else
	    {
	      fr<<endl<<"Matrix B_"<<m<<endl; 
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

  return 1;
}

//====================================================================================

/* Tools.cc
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

#include "Tools.h"

//##########################################################################################

//ln n!

double lnfactorielle(int n)
{
  double f,c;
  f=0;
  c=1.0;
  while(c<=double(n))
    {

      f=f+log(c);
      c=c+1;
    }
  return f;
}

//##########################################################################################

//Calcul n!

double factorielle(int n)
{
  double f,c;
  f=1.0;
  c=1.0;
  while(c<=double(n))
    {
      f=f*c;
      c=c+1;
    }
  return f;
}

//##########################################################################################

//Calcul C_n^p

double comb(int n, int p)
{
  double f,c;
  if (p<n-p)
    {
      f=1.0;
      c=double(p+1);
      while(c<=double(n))
 	{
 	  f=f*c;
 	  c=c+1;
 	}
      f=f/factorielle(n-p);
    }
  else
    {
      f=1.0;
      c=double(n-p+1);
      while(c<=double(n))
 	{
 	  f=f*c;
 	  c=c+1;
 	} 
      f=f/factorielle(p);
    }
  return f;
}

//##########################################################################################

//Calcul ln C_n^p

double lncomb(int n, int p)
{
  double f,c;
  if (p<n-p)
    {
      f=0;
      c=double(p+1);
      while(c<=double(n))
 	{
 	  f=f+log(c);
 	  c=c+1;
 	}
      f=f-lnfactorielle(n-p);
      //f=exp(f);
    }
  else
    {
      f=0;
      c=double(n-p+1);
      while(c<=double(n))
 	{
 	  f=f+log(c);
 	  c=c+1;
 	} 
      f=f-lnfactorielle(p);
      //f=exp(f);
    }
  return f;
}

//##########################################################################################

int compare(char * a, char * b)
{
  int i;
  int s=0;
  for(i=0;i<18;i++)
    {
      s=s+(a[i]==b[i]);
    }
  if (s==18)
    {
      return 1;
    }
  return 0;
}


//##########################################################################################

int Multinomial_1_Draw ( int dim, double * param )
{
  double sum = 0.;
  double random = double(rand())/double(RAND_MAX);
  for ( int i=0; i<dim; i++)
    {
      sum += param[i];
      if ( random<sum ) return i;
      if ((sum<1)&&(i==dim-1)) 
	{
	  cerr<<"Sum of Param of Multinom.<1";
	  return 0;
	} 
    }
  return(dim-1);
}

//##########################################################################################

double amat(double t)
{
  double r;
  r= 1-3*t*t+2*t*t*t;
  return r;
}

//##########################################################################################

double bmat(double t)
{
  double r;
  r= t-2*t*t+t*t*t;
  return r;
}

//##########################################################################################

void normalA(double *** A, int nbl, int nbc, double AMIN)
{
  int i,j,u,v;
  int ** amin = new int * [nbl];
  amin[0]= new int [nbl*nbc];
  for(i=1;i<nbl;i++)
    {
      amin[i]=amin[i-1]+nbc;
    }

  for(i=0;i<nbl;i++)
    {
      for(j=0;j<nbc;j++)
	{
	  amin[i][j]=0;
	}
    }


  double sumamin=0;
  double sumla=0;

  for(u=0;u<nbl;u++)
    {
      sumamin=0;
      sumla=0;
      for(v=0;v<nbc;v++)
	{	
	  //AMIN 
	  if(A[u][v][0]<AMIN)
	    {
	      amin[u][v]=1;
	      sumamin+=1;
	      A[u][v][0]=AMIN;
	    } 
	  //Sum of good terms
	  if(amin[u][v]==0)
	    {    
	      sumla+= A[u][v][0];
	    }	   
	} 
      for(v=0;v<nbc;v++)
	{	
	  //AMIN  
	  if(amin[u][v]==0)
	    {    
	      A[u][v][0]=A[u][v][0]/sumla - sumamin*AMIN/(nbc-sumamin);
	    }
	}
    }

  delete[] amin[0];
  delete[] amin;

}
  





void normalB(double *** B, int nbl, int nbc, double BMIN, double BMAX)
{
  int i,j,u,v;
  int ** bmax = new int * [nbl];
  bmax[0]= new int [nbl*nbc];
  for(i=1;i<nbl;i++)
    {
      bmax[i]=bmax[i-1]+nbc;
    }
  
  int ** bmin = new int * [nbl];
  bmin[0]= new int [nbl*nbc];
  for(i=1;i<nbl;i++)
    {
      bmin[i]=bmin[i-1]+nbc;
    }

  for(i=0;i<nbl;i++)
    {
      for(j=0;j<nbc;j++)
	{
	  bmin[i][j]=0;
	  bmax[i][j]=0;
	}
    }

  double sumbmax=0;
  double sumbmin=0;
  double suml=0;
  double Totalb=0;
  for(u=0;u<nbl;u++)
    {
      sumbmax=0;
      sumbmin=0;
      suml=0;
      for(v=0;v<nbc;v++)
	{	
	  //BMAX BMIN
	  if(B[u][v][1]>BMAX)
	    {
	      bmax[u][v]=1;
	      sumbmax+=1;
	      B[u][v][1]=BMAX;
	    }	
	  if(B[u][v][1]<BMIN)
	    {
	      bmin[u][v]=1;
	      sumbmin+=1;
	      B[u][v][1]=BMIN;
	    }	 
	  //Sum of good terms
	  if((bmax[u][v]==0)&&(bmin[u][v]==0))
	    {
	      suml+= B[u][v][1];
	    } 
	} 
      Totalb= suml + BMIN*sumbmin + BMAX*sumbmax;
      for(v=0;v<nbc;v++)
	{	
	  //BMAX BMIN	  
	  if((bmax[u][v]==0)&&(bmin[u][v]==0))
	    {
	      B[u][v][1]=B[u][v][1]-(Totalb/double(nbc-(sumbmin+sumbmax)));
	    } 	 
	}
    }
  delete[] bmin[0];
  delete[] bmin;
  delete[] bmax[0];
  delete[] bmax;
}

void decompose(int u, int order, int size, int * tab)
{
  int i,j,k;
  j=u;
  for(i=0;i<order;i++)
    {
      k=int(pow(double(size),double(order-(i+1))));
      tab[i]=j/k;
      j=j%k;
    }
}

//##########################################################################################
bool is_number(const std::string& s)
{
    std::string::const_iterator it = s.begin();
    while (it != s.end() && std::isdigit(*it)) ++it;
    return !s.empty() && it == s.end();
}
//##########################################################################################

// dim(M) = alpha^order x alpha^order
// dim(Pi)= alpha^order x alpha
// dim(MPi) = alpha^order x alpha^order

void product(double **M, double **Pi,double **MPi,int alpha, int order)
{
  int l,lp,cp;
  int nbl = int(pow(double(alpha),order)) ;
  int nbl2 = int(pow(double(alpha),order-1)) ;
  for (l=0;l<nbl;l++)
    {
      for (cp=0;cp<nbl;cp++)
	{
	  MPi[l][cp]=0;
	  lp=cp/alpha;
	  while (lp< nbl)
	    {
	      MPi[l][cp]=MPi[l][cp] + M[l][lp]*Pi[lp][cp%alpha];
	      lp=lp+nbl2;
	    }
	}
    }

}

//dim(A) = nbl * nb
//dim(B) = nb * nbc
//dim(AB) = nbl * nbc
void product(double **A, double **B,double **AB, int nbl,int nbc, int nb)
{
  int i,j,k;
  for (i=0;i<nbl;i++)
    {
      for (j=0;j<nbc;j++)
	
	{
	  AB[i][j]=0;
	  for(k=0;k<nb;k++)
	    {
	      AB[i][j]=AB[i][j]+A[i][k]*B[k][j];
	    }
	}
    }  
}

//dim(a) = 1 * nb
//dim(B) = nb * nbc
//dim(AB) = 1 * nbc
void product(double *a, double **B,double *aB, int nbc, int nb)
{
  int j,k;
  for (j=0;j<nbc;j++)
    
    {
      aB[j]=0;
      for(k=0;k<nb;k++)
	{
	  aB[j]=aB[j]+a[k]*B[k][j];
	}
    }
}  

//dim(A) = nbl * nb
//dim(b) = nb *1
//dim(AB) = nbl * 1
void product(double **A, double *b,double *Ab, int nbl, int nb)
{
  int i,k;
  for (i=0;i<nbl;i++)
    {
      Ab[i]=0;
      for(k=0;k<nb;k++)
	{
	  Ab[i]=Ab[i]+A[i][k]*b[k];
	}
    }
}  

//dim(a) = 1 * nb
//dim(b) = nb *1
//dim(ab) = 1 * 1
double product(double *a, double *b, int nb)
{
  int k;
  double ab =0;
  for(k=0;k<nb;k++)
    {
      ab=ab+a[k]*b[k];      
    }
  return ab;
}

//###################################################################################

// Reading of a configuration (model) file, with checks

void config_error(const char * file, const string & message)
{
  cerr<<"Error reading the configuration file "<<file<<": "<<message<<"."<<endl;
  cerr<<"The configuration file must be written by DRIMM (option -out), without comments."<<endl;
  exit(1);
}

// Method of the model (first value of the file): 0 (-Poly), 1 (-SpM), 2 (-SpH), 3 (-Spl),
// 4 (-PolyM) or 5 (-Softmax)
int config_method(const char * file)
{
  ifstream cf(file);
  if (!cf.good())
    {
      config_error(file, "unable to open the file");
    }
  int method;
  config_read(cf, method, file, "method");
  if ((method < 0) || (method > 5))
    {
      ostringstream oss;
      oss<<"unknown method "<<method<<" (0 to 5)";
      config_error(file, oss.str());
    }
  return method;
}

void config_check_header(const char * file, int alphabet_size, long n, int order, int degree)
{
  ostringstream oss;
  if (alphabet_size < 2)
    {
      oss<<"bad alphabet size "<<alphabet_size;
    }
  else if (n < 1)
    {
      oss<<"bad model size "<<n;
    }
  else if ((order < 0) || (pow(double(alphabet_size), order + 1) > 1e8))
    {
      oss<<"bad order "<<order;
    }
  else if ((degree < 0) || (degree > 1000))
    {
      oss<<"bad degree "<<degree;
    }
  if (!oss.str().empty())
    {
      config_error(file, oss.str());
    }
}

// Nothing but blanks after the last coefficient
void config_check_end(istream & cf, const char * file)
{
  cf >> ws;
  if (!cf.eof())
    {
      config_error(file, "unexpected data after the last coefficient");
    }
}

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

/* Drifting_Markov.cc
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

#include "Drifting_Markov.h"

//////////////////
// CONSTRUCTORS //
//////////////////

// //###################################################################################

// // Constructor from one sequence : model size = sequence size

// Drifting_Markov::Drifting_Markov(const Sequence & seq)
// {
//   //Initialization of private members
//   _order= seq.tell_order();
//   _alphabet_size = seq.tell_alphabet_size(); 
//   _tPi=_alphabet_size * int(pow(double(_alphabet_size),_order));
//   _n = seq.tell_length();
// }

// //###################################################################################

// //Constructor from many sequences : model size = first sequence size 

// Drifting_Markov::Drifting_Markov(const SequenceSet & seqset)
// {
//   //Initialization of private members
//   _order= seqset(0).tell_order();
//   _alphabet_size = seqset(0).tell_alphabet_size(); 
//   _tPi=_alphabet_size * int(pow(double(_alphabet_size),_order));
//   _n = seqset(0).tell_length();
// }

//###################################################################################

// Constructor from one sequence : model size > sequence size

Drifting_Markov::Drifting_Markov(const Sequence & seq, long n)
{
  //Initialization of private members
  _order= seq.tell_order();
  _alphabet_size = seq.tell_alphabet_size(); 
  _tPi=_alphabet_size * int(pow(double(_alphabet_size),_order));
  _model_size_given = true; 
  _eval_size = 0;

  if (n==0)
    {
      _n=seq.tell_length() - 1;
      _model_size_given = false; 
    }
  else
    {
      _n=n;
    }
 
}

//###################################################################################

//Constructor from many sequences : each model size + 1 >= each sequence size

Drifting_Markov::Drifting_Markov(const SequenceSet & seqset, long * n)
{
  //Initialization of private members
  _order= seqset(0).tell_order();
  _alphabet_size = seqset(0).tell_alphabet_size(); 
  _tPi=_alphabet_size * int(pow(double(_alphabet_size),_order));
  _model_size_given = true; 
  _eval_size = 0;

  int i;
  int nbs=seqset.tell_nb_sequence();
  if (n==NULL)
    {
      _n=seqset(0).tell_length() - 1;
       for(i=1;i<nbs;i++)
	{
	  if(seqset(i).tell_length() -1 >_n)
	    {
	      _n = seqset(i).tell_length() -1 ;
	    }
	}
      _model_size_given = false; 
    }
  else
    {
      _n=n[0];
      for (i=1;i<nbs;i++)
	{
	  if(n[i]>_n)
	    {
	      _n =n[i];	      
	    }
	}
    }
  
}

//###################################################################################

Drifting_Markov::Drifting_Markov()
{
  _eval_size = 0;
}

//###################################################################################

Drifting_Markov::Drifting_Markov(Drifting_Markov & C)
{
  _alphabet_size = C._alphabet_size;
  _tPi = C._tPi;
  _order = C._order;
  _n=C._n;
  _model_size_given = C._model_size_given;
  _eval_size = 0;
}
////////////////
// DESTRUCTOR //
////////////////

//###########################################################################################

Drifting_Markov::~Drifting_Markov(){}

//###########################################################################################

//Log_likelihood
double Drifting_Markov::log_likelihood(const Sequence & seq, long neval)
{
  //DRIMM 2.8.4: the initial law (stationary law of Pi_{(k-1)/n}) is that of the model (as in
  //drimmR), the transitions are at the positions t/neval
  _eval_size = 0;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  int i,j;
  long t; 
  long size = seq.tell_length() ;
  double L=0; 
  int mot;
  int code;
  if(_order==0)
    {
      if ((neval>0)&&(neval!=_n)) {_eval_size=neval;}
      for(t=_order;t<size;t++)
	{
	  code=seq.tell_code(t);
	  if(code<0)
	    //PROBLEME DES LETTRES INVALIDES ex : aappaa à l'ordre 2 fera 0.25*Pi(0)*0.25^4
	    //au lieu de 0.25*Pi(0)*0.25^3*Pi(0)
	    {
	      L=L+ log(pow(1.0/double(nbc), double(_order+1)));
	      t=t+_order;
	    }
	  else
	    {
	      mot=code; 
	      L=L+log(Pi(t,mot)); 
	    }
	} 
    }
  else
    {
      //Code of words of size _order between ud and uf
      int uf=0;
      for(i=1;i<_order+1;i++)
	{
	  uf+=int(pow(double(_alphabet_size),i));
	}    
      int ud=0;
      for(i=1;i<_order;i++)
	{
	  ud+=int(pow(double(_alphabet_size),i));
	}

      //first order letters with stationary laws
      code=seq.tell_code(_order-1);
      Markov Pi_t(_alphabet_size,_order);
      for(i=0;i<nbl;i++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      Pi_t(j+nbc*i)=Pi(_order-1,i,j);
	    }
	}
      Pi_t.compute_stat_law(true);
  
      if(code-ud<0)
	{
	  //PROBLEME DES LETTRES INVALIDES
	  double plus= log(pow(1.0/double(nbc), double(_order)));
	  L=L+ plus;
	}
      else
	{
	  //DRIMM 2.7: a stationary probability equal to 0 can be computed as a tiny
	  //negative number (Arnoldi, e.g. -9.4e-18): its log was nan and so was L.
	  //It is set to 0 (log = -inf).
	  double mu=Pi_t.Mu(code-ud);
	  if (mu<0) {mu=0;}
	  double plus=log(mu);
	  L=L+ plus;
	}

      //Rest of the sequence
      if ((neval>0)&&(neval!=_n)) {_eval_size=neval;}
      for(t=_order;t<size;t++)
	{
	  code=seq.tell_code(t);
	  if(code-uf<0)
	    //PROBLEME DES LETTRES INVALIDES ex : aappaa à l'ordre 2 fera 0.25*Pi(0)*0.25^4
	    //au lieu de 0.25*Pi(0)*0.25^3*Pi(0)
	    {
	      L=L+ log(pow(1.0/double(nbc), double(_order+1)));
	      t=t+_order;
	    }
	  else
	    {
	      mot=code-uf; 
	      L=L+log(Pi(t,mot));
	    }
	}
    }
  _eval_size = 0;
  return L;
}

//###########################################################################################

//AIC
double Drifting_Markov::AIC(const Sequence & seq, long neval)
{
  double AIC;
  double L=log_likelihood(seq,neval);
  AIC=-2*L+2*nb_param();

  return AIC;
}

//###########################################################################################

//BIC
double Drifting_Markov::BIC(const Sequence & seq, long neval)
{
  double BIC;
  double L=log_likelihood(seq,neval);
  long size = seq.tell_length() ;
  BIC=-2*L+nb_param()*log(double(size));

  return BIC;
}

//###########################################################################################

double Drifting_Markov::proba_stat(long t, int letter)
{
  if ((letter<0)||(letter>_alphabet_size-1))
    {
      cout<<"Error proba_stat: letter not correct"<<endl;
      return 0;
    }

  double result=0;
  if(_order==0)
    {
      int i;
      double * law= new double[_alphabet_size];
      for (i=0;i<_alphabet_size;i++)
	{
	  law[i]=Pi(t,0,i);
	}	 
      result= law[letter];
      delete[] law;
      return result;
    }
  else
    {
      int i,j;
      int nbc=_alphabet_size;
      int nbl= int(pow(double(_alphabet_size),_order));
      Markov Pi_t(_alphabet_size,_order);
      for(i=0;i<nbl;i++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      Pi_t(j+nbc*i)=Pi(t,i,j);
	    }
	}
      Pi_t.compute_stat_law(true);
   
      double * law= new double[_alphabet_size];
      for (i=0;i<_alphabet_size;i++)
	{
	  law[i]=0;
	}
      for(j=0;j<nbc;j++)
	{
	  for(i=j;i<nbl;i=i+nbc)
	    {
	      law[j]=law[j]+Pi_t.Mu(i);
	    }
	}
      result= law[letter];
      delete[] law;
      return result;
    }
  return 0;
}

//###########################################################################################

void Drifting_Markov::proba_stat_evol(int num, long in, long out, char * output_file)
{
  if(VERBOSE)
    {
      cout<<"Evolution of stationary laws..."<<endl;
    }
  if(_order==0)
    {
      int i,j;
      long t;
      long n=out-in;
      //For the too long sequence
      int pas= n/10000 +1; //"+1" for sequence size smaller than 10000
      int nbc=_alphabet_size;
     
      ostringstream trace_file;
      trace_file << output_file <<".trace_stat_"<<num<<"_"<<in<<"_"<<out<<".out";
      ofstream tr;
      tr.open(trace_file.str().c_str());

      for(t=in;t<=out;t=t+pas)
	{
	  double * law= new double[_alphabet_size];
	  for (i=0;i<_alphabet_size;i++)
	    {
	      law[i]=Pi(t,0,i);
	    }
	  //Print trace file
	  tr<<t<<" ";
	  for(j=0;j<nbc;j++)
	    {
	      tr<<law[j]<<" ";
	    }
	  tr<<endl;
   
	  delete[] law;

	}
       tr.close();   
       if(VERBOSE)
	 {
	   cout<<"Output file: "<< output_file<<".trace_stat_"<<num<<"_"<<in<<"_"<<out<<".out"<<endl;
	 }
    }
  else
    {
      int i,j;
      long t;
      long n=out-in;
      //For the too long sequence
      int pas= n/10000 +1; //"+1" for sequence size smaller than 10000
      int nbc=_alphabet_size;
      int nbl= int(pow(double(_alphabet_size),_order));
      Markov Pi_t(_alphabet_size,_order);
  
      ostringstream trace_file;
      trace_file << output_file <<".trace_stat_"<<num<<"_"<<in<<"_"<<out<<".out";
      ofstream tr;
      tr.open(trace_file.str().c_str());

      for(t=in;t<=out;t=t+pas)
	{
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<nbc;j++)
		{
		  Pi_t(j+nbc*i)=Pi(t,i,j);
		}
	    }
	  Pi_t.compute_stat_law(true);

	  double * law= new double[_alphabet_size];
	  for (i=0;i<_alphabet_size;i++)
	    {
	      law[i]=0;
	    }
	  for(j=0;j<nbc;j++)
	    {
	      for(i=j;i<nbl;i=i+nbc)
		{
		  law[j]=law[j]+Pi_t.Mu(i);
		}
	    }

	  //Print trace file
	  tr<<t<<" ";
	  for(j=0;j<nbc;j++)
	    {
	      tr<<law[j]<<" ";
	    }
	  tr<<endl;
   
	  delete[] law;

	}
      tr.close();  
      if(VERBOSE)
	{
	  cout<<"Output file: "<< output_file <<".trace_stat_"<<num<<"_"<<in<<"_"<<out<<".out"<<endl;
	}
    }
}

//###########################################################################################

void Drifting_Markov::proba_stat_evol(int num, char * output_file)
{
  proba_stat_evol(num,0,_n, output_file);
}

//###########################################################################################

void Drifting_Markov::distrib_evol(int num, long in, long out, char * output_file)
{
  if(VERBOSE)
    {
      cout<<"Evolution of distributions..."<<endl;
    }
  if(_order==0)
    {
      int i,j;
      long t;
      long n=out-in;
      //For the too long sequence
      int pas= n/10000 +1; //"+1" for sequence size smaller than 10000
      int nbc=_alphabet_size;    

      ostringstream trace_file;
      trace_file << output_file <<".trace_dist_"<<num<<"_"<<in<<"_"<<out<<".out";
   
      ofstream tr;
      tr.open(trace_file.str().c_str());

      for(t=in;t<=out;t=t+pas)
	{
	  double * law= new double[_alphabet_size];
	  for (i=0;i<_alphabet_size;i++)
	    {
	      law[i]=Pi(t,0,i);
	    }
	  //Print trace file
	  tr<<t<<" ";
	  for(j=0;j<nbc;j++)
	    {
	      tr<<law[j]<<" ";
	    }
	  tr<<endl;
   
	  delete[] law;

	}
       tr.close(); 
       if(VERBOSE)
	 {
	   cout<<"Output file: "<< output_file <<".trace_dist_"<<num<<"_"<<in<<"_"<<out<<".out"<<endl;
	 }
    }
  else
    {
      //DRIMM 2.8.2: exact law of X_t. The joint law w of the last k letters is propagated
      //(2.8.1 replaced it by the product of the laws of the k letters, which is exact only
      //for k = 1). Law of X_in..X_{in+k-1}: stationary law of Pi_{(in+k-1)/n}.
      int i,j,u,v;
      double sum;
      long t;
      long n=out-in;
      //For the too long sequence
      int pas= n/10000 +1; //"+1" for sequence size smaller than 10000
      int nbc=_alphabet_size;
      int nbl= int(pow(double(_alphabet_size),_order));
      Markov Pi_t(_alphabet_size,_order);

      ostringstream trace_file;
      trace_file << output_file <<".trace_dist_"<<num<<"_"<<in<<"_"<<out<<".out";

      ofstream tr;
      tr.open(trace_file.str().c_str());

      double * w= new double[nbl];
      double * w2= new double[nbl];
      double * law= new double[nbc];
      int * tab= new int[_order];

      for(i=0;i<nbl;i++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      Pi_t(j+nbc*i)=Pi(in+_order-1,i,j);
	    }
	}
      Pi_t.compute_stat_law(true);
      sum=0;
      for(u=0;u<nbl;u++)
	{
	  w[u]=Pi_t.Mu(u);
	  if(w[u]<0) w[u]=0;
	  sum+=w[u];
	}
      for(u=0;u<nbl;u++)
	{
	  w[u]=w[u]/sum;
	}

      //Laws of the first k letters (marginals of w)
      for(int l=0;l<_order;l++)
	{
	  for(v=0;v<nbc;v++)
	    {
	      law[v]=0;
	    }
	  for(u=0;u<nbl;u++)
	    {
	      decompose(u,_order,_alphabet_size,tab);
	      law[tab[l]]+=w[u];
	    }
	  tr<<in+l<<" ";
	  for(v=0;v<nbc;v++)
	    {
	      tr<<law[v]<<" ";
	    }
	  tr<<endl;
	}

      //Laws of X_t, t = in+k .. out
      for(t=in+_order;t<=out;t++)
	{
	  for(u=0;u<nbl;u++)
	    {
	      w2[u]=0;
	    }
	  for(u=0;u<nbl;u++)
	    {
	      if(w[u]==0) continue;
	      for(v=0;v<nbc;v++)
		{
		  double p=Pi(t,u,v);
		  if(p>0)
		    {
		      w2[(u*nbc+v)%nbl]+=w[u]*p;
		    }
		}
	    }
	  sum=0;
	  for(u=0;u<nbl;u++)
	    {
	      sum+=w2[u];
	    }
	  for(u=0;u<nbl;u++)
	    {
	      w[u]=w2[u]/sum;
	    }
	  //Print trace file
	  if((t%pas)==0)
	    {
	      for(v=0;v<nbc;v++)
		{
		  law[v]=0;
		}
	      for(u=0;u<nbl;u++)
		{
		  law[u%nbc]+=w[u];
		}
	      tr<<t<<" ";
	      for(v=0;v<nbc;v++)
		{
		  tr<<law[v]<<" ";
		}
	      tr<<endl;
	    }
	}
      tr.close();
      if(VERBOSE)
	{
	  cout<<"Output file: "<< output_file <<".trace_dist_"<<num<<"_"<<in<<"_"<<out<<".out"<<endl;
	}

      delete[] w;
      delete[] w2;
      delete[] law;
      delete[] tab;
    }
}

//###########################################################################################

void Drifting_Markov::distrib_evol(int num, char * output_file)
{
  distrib_evol(num,0,_n, output_file);
}

//###########################################################################################

void Drifting_Markov::simulation(char * alphabet_file, ofstream& sim)
{
  Translator alpha(alphabet_file);
  int i,j;
  long t;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  // sim<<">simulation"<<endl;

  if(_order==0)
    {
      
      int prec;
      string letter;
      double * vect= new double [nbc];
      for(t=0;t<=_n;t++) // X_0 .. X_n: n + 1 letters (DRIMM 2.8.1: 2.8 stopped at n - 1)
	{
	  for(i=0;i<nbc;i++)
	    {
	      vect[i]=Pi(t,0,i);
	    }
	  //letter/cod with probabilities vect
	  //Stock in prec
	  //prec is prefix cod (cod begin at 0)
	  prec=Multinomial_1_Draw(nbc, vect);
	  letter=alpha.int_to_str(prec);
	  sim<<letter;
	}
      delete[] vect;
    }
  else
    {
      Markov Pi_0(_alphabet_size,_order);
 
      for(i=0;i<nbl;i++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      Pi_0(j+nbc*i)=Pi(_order-1,i,j); // DRIMM 2.8.2: law of X_0..X_{k-1} = stationary law of Pi_{(k-1)/n} (2.8.1: Pi_0)
	    }
	}
      Pi_0.compute_stat_law(true);

      int prec;
      int code;
      double * mu_0= new double [nbl];
      for(i=0;i<nbl;i++)
	{
	  mu_0[i]=Pi_0.Mu(i);
	}
      //letter/cod with probabilities mu_0 
      //Stock in prec
      code=Multinomial_1_Draw(nbl, mu_0); 
      prec=code;  
      string word="";  
      for(i=0;i<_order;i++)
	{
	  word=alpha.int_to_str(code%nbc)+word;
	  code=code/nbc;
	}
      sim<<word;

      string letter;
      double * vect= new double [nbc];
      for(t=_order;t<=_n;t++)
	{
	  for(i=0;i<nbc;i++)
	    {
	      vect[i]=Pi(t,prec,i);
	    }
	  //letter/cod with probabilities vect
	  //Stock in prec
	  //prec is prefix cod (cod begin at 0)
	  //prec is the code of the last k letters (DRIMM 2.8.2: 2.8.1 kept only the last letter,
	  //so that the models of order k >= 2 were simulated with the contexts a..a x)
	  int v=Multinomial_1_Draw(nbc, vect);
	  prec=(prec*nbc+v)%nbl;
	  letter=alpha.int_to_str(v);
	  sim<<letter;
	}  
      delete[] mu_0;
      delete[] vect;
    }
}

//###########################################################################################

//Model size
long Drifting_Markov::length()
{
  long n;
  n=_n;
  return n;
}

//###########################################################################################

//Order  
short Drifting_Markov::order()
{
  short n;
  n=_order;
  return n;
}

//###########################################################################################

//Alphabet_size
int Drifting_Markov::alphabet_size()
{
  int n;
  n=_alphabet_size;
  return n;
}

//###########################################################################################

void Drifting_Markov::print_Pit(long t, ofstream& pit)
{
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  int i,j;
  for(i=0;i<nbl;i++)
    {
      for(j=0;j<nbc;j++)
	{
	  pit<<Pi(t,i,j)<<" "; 
	} 
      pit<<endl; 
    }
  pit<<endl;
}



// //###########################################################################################
// //Product of Pi_t from t=k1 to t=k2
// void Drifting_Markov::Pi_k1k2(long k1,long k2, double **Pik1k2)
// {
//   if(k2-k1>=_order -1)
//     {
//       if (_order==0)
// 	{
// 	}
//       if (_order==1)
// 	{
// 	}
//       if (_order>1)
// 	{
// 	}
//     }
//   else
//     {
//       //put an error message in the drimm.cc file
//     }

// }


// //###########################################################################################

//Reliability
void Drifting_Markov::R(int num,long k1,long k2,int s1, char * output_file)
{ 
  long t;
  int i,j;
  int nbl = int(pow(double(s1),_order)) ; 
  int nbc= int(pow(double(s1),_order))  ; 
  double R;

  double ** Z;
  //Initialisation of PRODPI
  double ** PRODPI = new double * [nbl];
  PRODPI[0]= new double [nbl * nbc];
  for (i=1; i<nbl; i++)
    {
      PRODPI[i] = PRODPI[i-1]+nbc;
    }
  
  //Initialisation of PROD
  double ** PROD = new double * [nbl];
  PROD[0]= new double [nbl * nbc];
  for (i=1; i<nbl; i++)
    {
      PROD[i] = PROD[i-1]+nbc;
    }
  for(i=0;i<nbl;i++)
    {
      for(j=0;j<nbc;j++)
	{
	  PROD[i][j]=0;  
	}
    }
  for(i=0;i<nbl;i++)
    {
      for(j=0;j<s1;j++)
	{
	  PROD[i][(i*s1)%nbl+j]=Pi(1,i,j);  // We start to 1 (position 0 deals with initial law).
	}
    }
  
  //Initialisation of Pi_t_UU
  double ** Pi_t_UU = new double * [nbl];
  Pi_t_UU[0]= new double [nbl * s1];
  for (i=1; i<nbl; i++)
    {
      Pi_t_UU[i] = Pi_t_UU[i-1]+s1;
    }
  // Initialisation of alphaPROD
  double * alphaPROD = new double [nbl];
  for (i=0;i<nbl;i++)
    {
      alphaPROD[i]=0;
    }
 
  // Initial law
  double * alpha = new double [nbl];
  for (i=0;i<nbl;i++)
    {
      alpha[i]=1./nbl; 
    }
  // Indicator (only used for order 1)
  double * I =new double[nbl];
    for (i=0;i<nbl;i++)
      {
	I[i]=1; 
      }
  
  // Different order cases
  if (_order==1)
    {
      ostringstream trace_file;
      trace_file << output_file <<".trace_R_"<<num<<"_"<<s1<<"_"<<k1<<"_"<<k2<<".out";	  
      ofstream tr;
      tr.open(trace_file.str().c_str());
      if(VERBOSE)
	 {
	   cout<<"Output file: "<< output_file<<".trace_R_"<<num<<"_"<<s1<<"_"<<k1<<"_"<<k2<<".out"<<endl;
	 }
      if(k1==0)
	{
	  tr<<0<<" "<<"1"<<endl;
	  k1=k1+1;
	}
      for(t=2;t<=k1;t++)
	{
	  //Initialisation of Pi_t_UU
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<s1;j++)
		{
		  Pi_t_UU[i][j]=Pi(t,i,j);   // WARNING for other orders
		}
	    }
  
	  // Product
	  product(PROD,Pi_t_UU,PRODPI,s1,_order);
	 	
	  Z=PROD;
	  PROD=PRODPI;
	  PRODPI=Z;
	      
	}
      if(k2!=0)
	{
	  product(alpha,PROD,alphaPROD,nbl,nbl);
	  R= product(alphaPROD,I,nbl);
	  tr<<k1<<" "<<R<<endl;
	}
      
      for(t=k1+1;t<=k2;t++)
	{
	  //Initialisation of Pi_t_UU
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<s1;j++)
		{
		  Pi_t_UU[i][j]=Pi(t,i,j);  
		}
	    }

	  // Product
	  product(PROD,Pi_t_UU,PRODPI,s1,_order);

	  Z=PROD;
	  PROD=PRODPI;
	  PRODPI=Z;
	  	
	  product(alpha,PROD,alphaPROD,nbl,nbl);
	  R= product(alphaPROD,I,nbl);
	  tr<<t<<" "<<R<<endl;
	}
      tr.close();

    }
  if (_order==0)
    {
      cout<<"Only order 1 for reliability measures"<<endl;
    }
  if (_order>1)
    {
      cout<<"Only order 1 for reliability measures"<<endl;
    }

}

//Availability
void Drifting_Markov::A(int num,long k1,long k2,int s1, char * output_file)
{
  long t;
  int i,j;
  int nbl = int(pow(double(_alphabet_size),_order)) ; 
  int nbc= int(pow(double(_alphabet_size),_order))  ; 
  double A;

  double ** Z;
  //Initialisation of PRODPI
  double ** PRODPI = new double * [nbl];
  PRODPI[0]= new double [nbl * nbc];
  for (i=1; i<nbl; i++)
    {
      PRODPI[i] = PRODPI[i-1]+nbc;
    }
  
  //Initialisation of PROD
  double ** PROD = new double * [nbl];
  PROD[0]= new double [nbl * nbc];
  for (i=1; i<nbl; i++)
    {
      PROD[i] = PROD[i-1]+nbc;
    }
  for(i=0;i<nbl;i++)
    {
      for(j=0;j<nbc;j++)
	{
	  PROD[i][j]=0;  
	}
    }
  for(i=0;i<nbl;i++)
    {
      for(j=0;j<_alphabet_size;j++)
	{
	  PROD[i][(i*_alphabet_size)%nbl+j]=Pi(1,i,j);  // We start to 1 (position 0 deals with initial law).
	}
    }
  
  //Initialisation of Pi_t_UU
  double ** Pi_t = new double * [nbl];
  Pi_t[0]= new double [nbl * _alphabet_size];
  for (i=1; i<nbl; i++)
    {
      Pi_t[i] = Pi_t[i-1]+_alphabet_size;
    }
  // Initialisation of alphaPROD
  double * alphaPROD = new double [nbl];
  for (i=0;i<nbl;i++)
    {
      alphaPROD[i]=0;
    }
 
  // Initial law
  double * alpha = new double [nbl];
  for (i=0;i<nbl;i++)
    {
      alpha[i]=1./nbl; 
    }
  // Indicator (only used for order 1)
  double * I =new double[nbl];
  for (i=0;i<s1;i++)
    {
      I[i]=1; 
    }
  for (i=s1+1;i<nbl;i++)
    {
      I[i]=0; 
    }
  
  // Different order cases
  if (_order==1)
    {
      ostringstream trace_file;
      trace_file << output_file <<".trace_A_"<<num<<"_"<<s1<<"_"<<k1<<"_"<<k2<<".out";	  
      ofstream tr;
      tr.open(trace_file.str().c_str());
      if(VERBOSE)
	{
	  cout<<"Output file: "<< output_file<<".trace_A_"<<num<<"_"<<s1<<"_"<<k1<<"_"<<k2<<".out"<<endl;
	}
      if(k1==0)
	{
	  A= product(alpha,I,nbl);
	  tr<<0<<" "<<A<<endl;

	  k1=k1+1;
	}
      for(t=2;t<=k1;t++)
	{
	  //Initialisation of Pi_t_UU
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<_alphabet_size;j++)
		{
		  Pi_t[i][j]=Pi(t,i,j);   // WARNING for other orders
		}
	    }
  
	  // Product
	  product(PROD,Pi_t,PRODPI,_alphabet_size,_order);
	 	
	  Z=PROD;
	  PROD=PRODPI;
	  PRODPI=Z;
	      
	}
      if(k2!=0)
	{
	  product(alpha,PROD,alphaPROD,nbl,nbl);
	  A= product(alphaPROD,I,nbl);
	  tr<<k1<<" "<<A<<endl;
	}
      
      for(t=k1+1;t<=k2;t++)
	{
	  //Initialisation of Pi_t_UU
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<_alphabet_size;j++)
		{
		  Pi_t[i][j]=Pi(t,i,j);  
		}
	    }

	  // Product
	  product(PROD,Pi_t,PRODPI,_alphabet_size,_order);

	  Z=PROD;
	  PROD=PRODPI;
	  PRODPI=Z;
	  	
	  product(alpha,PROD,alphaPROD,nbl,nbl);
	  A= product(alphaPROD,I,nbl);
	  tr<<t<<" "<<A<<endl;
	}
      tr.close();

    }
  if (_order==0)
    {
      cout<<"Only order 1 for reliability measures"<<endl;
    }
  if (_order>1)
    {
      cout<<"Only order 1 for reliability measures"<<endl;
    }

  
}

//Maintainability
void Drifting_Markov::M(int num,long k1,long k2,int s1, char * output_file)
{
  long t;
  int i,j;
  int nbl = int(pow(double(_alphabet_size - s1),_order)) ; 
  int nbc= int(pow(double(_alphabet_size -s1),_order))  ; 
  double M;

  double ** Z;
  //Initialisation of PRODPI
  double ** PRODPI = new double * [nbl];
  PRODPI[0]= new double [nbl * nbc];
  for (i=1; i<nbl; i++)
    {
      PRODPI[i] = PRODPI[i-1]+nbc;
    }
  
  //Initialisation of PROD
  double ** PROD = new double * [nbl];
  PROD[0]= new double [nbl * nbc];
  for (i=1; i<nbl; i++)
    {
      PROD[i] = PROD[i-1]+nbc;
    }
  for(i=0;i<nbl;i++)
    {
      for(j=0;j<nbc;j++)
	{
	  PROD[i][j]=0;  
	}
    }
  for(i=0;i<nbl;i++)
    {
      for(j=0;j<_alphabet_size-s1;j++)
	{
	  PROD[i][(i*(_alphabet_size - s1))%nbl+j]=Pi(1,i+s1,j+s1);  // We start to 1 (position 0 deals with initial law).
	}
    }
  
  //Initialisation of Pi_t_UU
  double ** Pi_t_DD = new double * [nbl];
  Pi_t_DD[0]= new double [nbl * (_alphabet_size - s1)];
  for (i=1; i<nbl; i++)
    {
      Pi_t_DD[i] = Pi_t_DD[i-1]+ (_alphabet_size - s1);
    }
  // Initialisation of alphaPROD
  double * alphaPROD = new double [nbl];
  for (i=0;i<nbl;i++)
    { 
      alphaPROD[i]=0;
    }
 
  // Initial law
  double * alpha = new double [nbl];
  for (i=0;i<nbl;i++)
    {
      alpha[i]=1./nbl; 
    }
  // Indicator (only used for order 1)
  double * I =new double[nbl];
    for (i=0;i<nbl;i++)
      {
	I[i]=1; 
      }
  
  // Different order cases
  if (_order==1)
    {
      ostringstream trace_file;
      trace_file << output_file <<".trace_M_"<<num<<"_"<<s1<<"_"<<k1<<"_"<<k2<<".out";	  
      ofstream tr;
      tr.open(trace_file.str().c_str());
      if(VERBOSE)
	{
	  cout<<"Output file: "<< output_file<<".trace_M_"<<num<<"_"<<s1<<"_"<<k1<<"_"<<k2<<".out"<<endl;
	}
      if(k1==0)
	{
	  tr<<0<<" "<<"0"<<endl;
	  k1=k1+1;
	}
      for(t=2;t<=k1;t++)
	{
	  //Initialisation of Pi_t_DD
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<(_alphabet_size - s1);j++)
		{
		  Pi_t_DD[i][j]=Pi(t,i+s1,j+s1);  // WARNING for other orders
		}
	    }
  
	  // Product
	  product(PROD,Pi_t_DD,PRODPI,_alphabet_size - s1,_order);
	 	
	  Z=PROD;
	  PROD=PRODPI;
	  PRODPI=Z;
	      
	}
      if(k2!=0)
	{
	  product(alpha,PROD,alphaPROD,nbl,nbl);
	  M= product(alphaPROD,I,nbl);
	  tr<<k1<<" "<<1-M<<endl;
	}
      
      for(t=k1+1;t<=k2;t++)
	{
	  //Initialisation of Pi_t_DD
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<(_alphabet_size - s1);j++)
		{
		  Pi_t_DD[i][j]=Pi(t,i+s1,j+s1);  
		}
	    }

	  // Product
	  product(PROD,Pi_t_DD,PRODPI,_alphabet_size - s1,_order);

	  Z=PROD;
	  PROD=PRODPI;
	  PRODPI=Z;
	  	
	  product(alpha,PROD,alphaPROD,nbl,nbl);
	  M= product(alphaPROD,I,nbl);
	  tr<<t<<" "<<1-M<<endl;
	}

    }
  if (_order==0)
    {
      cout<<"Only order 1 for reliability measures"<<endl;
    }
  if (_order>1)
    {
      cout<<"Only order 1 for reliability measures"<<endl;
    }
 
}


//BMP-failure rate
void Drifting_Markov::lb(int num,long k1,long k2,int s1, char * output_file)
{
  long t;
  int i,j;
  int nbl = int(pow(double(s1),_order)) ; 
  int nbc= int(pow(double(s1),_order))  ; 
  double R,Rp,lb;

  double ** Z;
  //Initialisation of PRODPI
  double ** PRODPI = new double * [nbl];
  PRODPI[0]= new double [nbl * nbc];
  for (i=1; i<nbl; i++)
    {
      PRODPI[i] = PRODPI[i-1]+nbc;
    }
  
  //Initialisation of PROD
  double ** PROD = new double * [nbl];
  PROD[0]= new double [nbl * nbc];
  for (i=1; i<nbl; i++)
    {
      PROD[i] = PROD[i-1]+nbc;
    }
  for(i=0;i<nbl;i++)
    {
      for(j=0;j<nbc;j++)
	{
	  PROD[i][j]=0;  
	}
    }
  for(i=0;i<nbl;i++)
    {
      for(j=0;j<s1;j++)
	{
	  PROD[i][(i*s1)%nbl+j]=Pi(1,i,j);  // We start to 1 (position 0 deals with initial law).
	}
    }
  
  //Initialisation of Pi_t_UU
  double ** Pi_t_UU = new double * [nbl];
  Pi_t_UU[0]= new double [nbl * s1];
  for (i=1; i<nbl; i++)
    {
      Pi_t_UU[i] = Pi_t_UU[i-1]+s1;
    }
  // Initialisation of alphaPROD
  double * alphaPROD = new double [nbl];
  for (i=0;i<nbl;i++)
    {
      alphaPROD[i]=0;
    }
 
  // Initial law
  double * alpha = new double [nbl];
  for (i=0;i<nbl;i++)
    {
      alpha[i]=1./nbl; 
    }
  // Indicator (only used for order 1)
  double * I =new double[nbl];
    for (i=0;i<nbl;i++)
      {
	I[i]=1; 
      }
  
  // Different order cases
  if (_order==1)
    {
      ostringstream trace_file;
      trace_file << output_file <<".trace_lb_"<<num<<"_"<<s1<<"_"<<k1<<"_"<<k2<<".out";	  
      ofstream tr;
      tr.open(trace_file.str().c_str());
      if(VERBOSE)
	{
	  cout<<"Output file: "<< output_file<<".trace_lb_"<<num<<"_"<<s1<<"_"<<k1<<"_"<<k2<<".out"<<endl;
	}
      if(k1==0)
	{
	  Rp=1;
	  tr<<0<<" "<<"0"<<endl;
	  k1=k1+1;
	}
      for(t=2;t<=k1;t++)
	{
	  //Initialisation of Pi_t_UU
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<s1;j++)
		{
		  Pi_t_UU[i][j]=Pi(t,i,j);   // WARNING for other orders
		}
	    }
  
	  // Product
	  product(PROD,Pi_t_UU,PRODPI,s1,_order);
	 	
	  Z=PROD;
	  PROD=PRODPI;
	  PRODPI=Z;
	      
	}
      if(k2!=0)
	{
	  product(alpha,PROD,alphaPROD,nbl,nbl);
	  R= product(alphaPROD,I,nbl);
	  lb=1-R/Rp;
	  tr<<k1<<" "<<lb<<endl;
	  Rp=R;
	}
      
      for(t=k1+1;t<=k2;t++)
	{
	  //Initialisation of Pi_t_UU
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<s1;j++)
		{
		  Pi_t_UU[i][j]=Pi(t,i,j);  
		}
	    }

	  // Product
	  product(PROD,Pi_t_UU,PRODPI,s1,_order);

	  Z=PROD;
	  PROD=PRODPI;
	  PRODPI=Z;
	  	
	  product(alpha,PROD,alphaPROD,nbl,nbl);
	  R= product(alphaPROD,I,nbl);
	  lb=1-R/Rp;
	  tr<<t<<" "<<lb<<endl;
	  Rp=R;
	}

    }
  if (_order==0)
    {
      cout<<"Only order 1 for reliability measures"<<endl;
    }
  if (_order>1)
    {
      cout<<"Only order 1 for reliability measures"<<endl;
    }

}


//RG-failure rate
void Drifting_Markov::r(int num,long k1,long k2,int s1, char * output_file)
{
  long t;
  int i,j;
  int nbl = int(pow(double(s1),_order)) ; 
  int nbc= int(pow(double(s1),_order))  ; 
  double R,Rp,lb,r;

  double ** Z;
  //Initialisation of PRODPI
  double ** PRODPI = new double * [nbl];
  PRODPI[0]= new double [nbl * nbc];
  for (i=1; i<nbl; i++)
    {
      PRODPI[i] = PRODPI[i-1]+nbc;
    }
  
  //Initialisation of PROD
  double ** PROD = new double * [nbl];
  PROD[0]= new double [nbl * nbc];
  for (i=1; i<nbl; i++)
    {
      PROD[i] = PROD[i-1]+nbc;
    }
  for(i=0;i<nbl;i++)
    {
      for(j=0;j<nbc;j++)
	{
	  PROD[i][j]=0;  
	}
    }
  for(i=0;i<nbl;i++)
    {
      for(j=0;j<s1;j++)
	{
	  PROD[i][(i*s1)%nbl+j]=Pi(1,i,j);  // We start to 1 (position 0 deals with initial law).
	}
    }
  
  //Initialisation of Pi_t_UU
  double ** Pi_t_UU = new double * [nbl];
  Pi_t_UU[0]= new double [nbl * s1];
  for (i=1; i<nbl; i++)
    {
      Pi_t_UU[i] = Pi_t_UU[i-1]+s1;
    }
  // Initialisation of alphaPROD
  double * alphaPROD = new double [nbl];
  for (i=0;i<nbl;i++)
    {
      alphaPROD[i]=0;
    }
 
  // Initial law
  double * alpha = new double [nbl];
  for (i=0;i<nbl;i++)
    {
      alpha[i]=1./nbl; 
    }
  // Indicator (only used for order 1)
  double * I =new double[nbl];
    for (i=0;i<nbl;i++)
      {
	I[i]=1; 
      }
  
  // Different order cases
  if (_order==1)
    {
      ostringstream trace_file;
      trace_file << output_file <<".trace_r_"<<num<<"_"<<s1<<"_"<<k1<<"_"<<k2<<".out";	  
      ofstream tr;
      tr.open(trace_file.str().c_str());
      if(VERBOSE)
	{
	  cout<<"Output file: "<< output_file<<".trace_r_"<<num<<"_"<<s1<<"_"<<k1<<"_"<<k2<<".out"<<endl;
	}
      if(k1==0)
	{
	  Rp=1;
	  tr<<0<<" "<<"0"<<endl;
	  k1=k1+1;
	}
      for(t=2;t<=k1;t++)
	{
	  //Initialisation of Pi_t_UU
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<s1;j++)
		{
		  Pi_t_UU[i][j]=Pi(t,i,j);   // WARNING for other orders
		}
	    }
  
	  // Product
	  product(PROD,Pi_t_UU,PRODPI,s1,_order);
	 	
	  Z=PROD;
	  PROD=PRODPI;
	  PRODPI=Z;
	      
	}
      if(k2!=0)
	{
	  product(alpha,PROD,alphaPROD,nbl,nbl);
	  R= product(alphaPROD,I,nbl);
	  lb=1-R/Rp;
	  r=-log(1-lb);
	  tr<<k1<<" "<<r<<endl;
	  Rp=R;
	}
      
      for(t=k1+1;t<=k2;t++)
	{
	  //Initialisation of Pi_t_UU
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<s1;j++)
		{
		  Pi_t_UU[i][j]=Pi(t,i,j);  
		}
	    }

	  // Product
	  product(PROD,Pi_t_UU,PRODPI,s1,_order);

	  Z=PROD;
	  PROD=PRODPI;
	  PRODPI=Z;
	  	
	  product(alpha,PROD,alphaPROD,nbl,nbl);
	  R= product(alphaPROD,I,nbl);
	  lb=1-R/Rp;
	  r=-log(1-lb);
	  tr<<t<<" "<<r<<endl;
	  Rp=R;
	}

    }
  if (_order==0)
    {
      cout<<"Only order 1 for reliability measures"<<endl;
    }
  if (_order>1)
    {
      cout<<"Only order 1 for reliability measures"<<endl;
    }
 
}



/* pvalue_dmm.cc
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
#include <config.h> // PACKAGE_VERSION (from configure.ac)
#include <unistd.h>

#include "Drifting_Markov.h"
#include "Polynomial.h"
#include "Polynomial_M.h"
#include "Softmax_M.h"
#include "Splines.h"
#include "Splines_M.h"
#include "Splines_H.h"
#include "Word.h"
#include "automate.h"

// Commentary in the shell
//DRIMM 2.7: no progress messages, the output is the result line only
int VERBOSE = 0;


//===========================================================================================
//===========================================================================================

//////////////////////
// LA FONCTION MAIN //
//////////////////////

//===========================================================================================

int main(int argc, char *argv[]) 
{     
  //Number of parameters in the command line
  int     num_arg=1 ; 
  //Words file
  char  * word=NULL  ;
  //Alphabet file
  char  * alphabet_file=NULL;  
  //Markov file (file of G. Nuel by xspatt program)
  //char * markov_file=NULL;
  //Config file (Polynomial)
  char * config_file=NULL;
  //Count words in the sequence
  int over=0;
  int Nobs=-1;

  //help?
  int h=0;
  
  while (num_arg < argc)
    {
      if ((strcmp (argv[num_arg], "-w") == 0) && (num_arg + 1 < argc))
	{
	  num_arg++ ;
	  word= argv[num_arg] ;
	  num_arg++ ;
	} 
      else
	if (strcmp (argv[num_arg], "-c") == 0)
	  {
	    
	    num_arg++ ;
	    if(num_arg  < argc && is_number(argv[num_arg]) )
	      {
		Nobs= atoi(argv[num_arg]); 
		num_arg++ ;
	      }
	    else
	      {
		cerr <<  "Unable to read -c <Nobs> " << endl;
		exit(1);		
	      }
	  } 
	else
	  if (strcmp (argv[num_arg], "-a") == 0)
	    {
	      num_arg++ ;
	      alphabet_file= argv[num_arg] ;
	      ifstream testfile(alphabet_file);
	      if (!testfile.good()) {
		cerr <<  "Unable to open file " << alphabet_file << endl;
		exit(1);
	      }
	      testfile.close();
				
	      num_arg++ ;
	    } 
	  else 
	    if (strcmp (argv[num_arg], "-cf") == 0)
	      {
		num_arg++ ;
		config_file= argv[num_arg] ;
		ifstream testfile(config_file);
		if (!testfile.good()) {
		  cerr <<  "Unable to open file " << config_file << endl;
		  exit(1);
		}
		testfile.close();
				
		num_arg++ ;
	      } 
	    else 
	      if (strcmp (argv[num_arg], "-h") == 0)
		{
		  num_arg++ ;
		  h=1;
		} 
	      else 
		{
		  cerr<<endl;
		  cerr<<"#######################"<<endl
		      <<"##### BAD OPTIONS #####"<<endl
		      <<"#######################"<<endl
		      <<endl;
		  cerr<<"PVALUEdmm is part of DRIMM v" PACKAGE_VERSION<<endl<<endl;
		  cerr << "WAY TO DO : "<<argv[0]<<endl
		       << " -w <word>"<<endl
		       << " -c <Nobs>=0>"<<endl
		       << " -a <alphabet_file>"<<endl
		       << " -cf <config_file>"<<endl
		       << " [-h]"
		       << endl<<endl;
		  return 1;
		}
    }
 


  if((h==1)||(num_arg==1))
    {
      cout<<endl;
      cout<<"##############################################################"
	  <<endl
	  <<"##########################          ##########################"
	  <<endl
	  <<"##########################   HELP   ##########################"
	  <<endl
	  <<"##########################          ##########################"
	  <<endl
	  <<"##############################################################"
	  <<endl
	  <<endl;

      cout<<"PVALUEdmm is part of DRIMM v" PACKAGE_VERSION<<endl<<endl;
      
      cout<<"Use 0: PVALUEdmm -h"
	  <<endl<<endl;

      cout<<"Use 1: PVALUEdmm "<<endl
	  << " -w <word>"<<endl
	  << " -c <Nobs>=0>"<<endl
	  << " -a <alphabet_file>"<<endl
	  << " -cf <config_file>"<<endl
	  << " [-h]" 
	  <<endl<<endl;


      cout<<"=============================================================================="<<endl;
      cout<<"                                   PVALUEdmm                                  "<<endl;
      cout<<"=============================================================================="<<endl;
      cout<<endl;
      cout<<"This program is dedicaced to the computation of pvalue of words."<<endl;
      cout<<"Results are given at this order:"<<endl; 
      cout<<" Word Nobs Expectation -log10(P(N>=Nobs)) P(N>=Nobs)  if  Nobs>=E(N)"<<endl;
      cout<<"                                 OR                                "<<endl;
      cout<<" Word Nobs Expectation +log10(P(N<=Nobs)) P(N<=Nobs)  if  Nobs<E(N) "<<endl;
      cout<<endl<<endl;
      
      cout<<"There is one way to use the program :"<<endl;
      cout<<"Use 1: DMM is given in a model file"<<endl<<endl;
      cout<< " -w <word>                                    Word to studied."<<endl; 
      cout<< " -c <Nobs>=0>                                 Number of occurrences of word."<<endl;
      cout<< " -a <alphabet_file>                           A file describing the alphabet to use." <<endl;
      cout<< " -cf <config_file>                            DMM is given by the config_file"<<endl;
      cout<< " -h                                           Print this help." <<endl;
      cout<<endl<<endl;
      return (h==1) ? 0 : 1; // -h: success; no argument: usage error (DRIMM 2.8)
    }

  int error=0;
  if (word == NULL)
    {
      cerr<<" Argument is missing : -w <word> ?"<<endl;
      error=1;
    }
  if (Nobs < 0)
    {
      cerr<<" Argument is bad defined : -c <Nobs>=0> ?"<<endl;
      error=1;
    }
  if (alphabet_file == NULL)
    {
      cerr<<" Argument is missing : -a <alphabet_file> ? "<<endl;
      error=1;
    }
  if (config_file==NULL)
    {
      cerr<<" Argument is missing : -cf <config_file> ? "<<endl;
      error=1;
    } 
  if (error == 1)
    {
      cerr<<endl;
      cerr<<" PVALUEdmm -h for help."<<endl<<endl;;
      return 1;
    }

  //==============//
  // Le programme //
  //==============//

  Translator alpha(alphabet_file);

  //========================================
  //Construction of a DMM by a model file
  Drifting_Markov * DMM;
  int method=config_method(config_file); // checked (DRIMM 2.8)
  switch(method){
  case 0 : DMM = new Polynomial(config_file); break;
  case 4 : DMM = new Polynomial_M(config_file); break;
  case 5 : DMM = new Softmax_M(config_file); break;
  case 1 : DMM = new Splines_M(config_file); break;
  case 2 : DMM = new Splines_H(config_file); break;
  default : DMM = new Splines(config_file); break; // method 3
  }


  //========================================
 
  
  int order=DMM->order();

  // The automaton (automate.cc) needs order >= 1 and a word strictly longer
  // than the order; otherwise it crashes or miscounts occurrences.
  if (order<1 || (int)strlen(word)<=order)
    {
      cerr<<"PVALUEdmm: unsupported case (model order = "<<order
	  <<", word length = "<<strlen(word)<<")."<<endl
	  <<"The word must be longer than the order and the order must be >= 1."<<endl;
      delete DMM;
      return 1;
    }

  //Algorithm of G. Nuel
 
  int i,j,k,t;
  int sequence_size= DMM->length();
  int alphabet_size= alpha.tell_alphabet_size();

  Word mot(word,alphabet_file);
  double expectation=mot.expect(sequence_size,*DMM);
  cout<<word<<" "<<Nobs<<" "<<expectation;
  if (expectation>Nobs)
    {
      over=0;
    }
  else
    {
      over=1;
    }

  //Number of starting states
  int nbst;
  if(order==0)
    {
      nbst=alphabet_size;
    }
  else
    {
      nbst = int(pow(double(alphabet_size), double(order)));
    }

  /***********************/
  /*** Initialization  ***/
  /***********************/
  //P and Q
  std::vector<short> alph;
  for (short k = 0 ; k < alphabet_size ; ++k) 
    alph.push_back(k);
  char s[alphabet_size];
  alpha.vect_to_word(s,alph);
  int size;
  Automate a = creer_automate(word, s, order, &size);
  int *values = get_automate(a, s, order, size);
  
  //DRIMM 2.7: the automaton is no longer printed (debugging output in the format of SPatt,
  //which was mixed with the result)
  //ecrire_automate(a,word, s, order, size);
  
  int PQ_order, PQ_alphabet_size;
  int * startcode = new int [nbst];	 
  int pos = 0;
  PQ_alphabet_size = values[pos]; ++pos;
  PQ_order = values[pos]; ++pos;
  if ((PQ_order!= order)||(PQ_alphabet_size!= alphabet_size))
    {
      cout<<endl<<"Error... Alphabet size or order bad defined"<<endl;
      return 1;  
    }
   for(i=0;i<nbst;i++)
    {
      startcode[i] = values[pos]; ++pos;
    }
  int nfst = values[pos]; ++pos;
  for(i=0;i<nfst;i++)
    {
      ++pos;
    }
  int nstates, Pnz, Qnz;
  nstates = values[pos]; ++pos;
  ++pos; // read of nz value
  Pnz = values[pos]; ++pos;
  Qnz = values[pos]; ++pos;
  int * dataP = new int [3*Pnz];
  int * fromP = &dataP[0];
  int * toP = &dataP[Pnz];
  int * contentP = &dataP[2*Pnz];

  int * dataQ = new int [3*Qnz];
  int * fromQ = &dataQ[0];
  int * toQ = &dataQ[Qnz];
  int * contentQ = &dataQ[2*Qnz];

  for(i=0;i<Pnz;i++)
    {
      fromP[i] = values[pos]; ++pos; 
      toP[i] = values[pos]; ++pos; 
      contentP[i] = values[pos]; ++pos; 
    }
  for(i=0;i<Qnz;i++)
    {
      fromQ[i] = values[pos]; ++pos; 
      toQ[i] = values[pos]; ++pos; 
      contentQ[i] = values[pos]; ++pos; 
    }
	  
  //++++++++++++++++++++
  //
  //  overrepresented
  //
  //++++++++++++++++++++

  if (over==1)
    {
      if (Nobs == 0)
	{
	  cout<<" "<<0;
	  cout<<" "<<1<<endl;
	}
      else
	{
	  //Initialization of x, y, z, mu.
	  double ** x= new double* [Nobs];
	  x[0]= new double[Nobs*nstates];

	  double ** y= new double* [Nobs];
	  y[0]= new double[Nobs*nstates];

	  double * z= new double[nstates];

	  for (i=1; i<Nobs; i++)
	    {
	      x[i] = x[i-1]+ nstates;
	      y[i] = y[i-1]+ nstates;
	    } 
	  for (i=0; i<Nobs; i++)
	    {
	      for(j=0;j<nstates;j++)
		{
		  x[i][j]=0;
		  y[i][j]=0;
		  z[j]=0;
		}
	    }
	      
	  /* Exact backward recursion, valid for drifting (non-homogeneous) models.
	   *
	   * The sequence is X_0..X_n (n = model size). The first `order` letters
	   * are drawn from mu (stationary law of Pi_0) and encoded in the starting
	   * automaton state; letter X_t (t = order..n) is drawn with Pi_t.
	   * After processing positions t+1..n, x[r-1][s] = P(at least r occurrences
	   * in X_{t+1}..X_n | automaton in state s at position t), r = 1..Nobs,
	   * and the level r = 0 is identically 1 (source term Q_t * 1).
	   *
	   * Nuel's algorithm 4over accumulates z = sum_beta R^beta v, which equals
	   * this quantity only when R does not depend on t (homogeneous model).
	   */
	  int n=sequence_size;
	  int tstoc=Pnz+Qnz;
	  double * Pi_stoc= new double [tstoc];
	  for(t=n;t>=order;t--)
	    {
	      for(j=0;j<Pnz;j++)
		{
		  Pi_stoc[j]=DMM->Pi(t,contentP[j]);
		}
	      for(j=Pnz;j<tstoc;j++)
		{
		  Pi_stoc[j]=DMM->Pi(t,contentQ[j-Pnz]);
		}
	      for(j=0;j<Nobs;j++)
		{
		  for(k=0;k<nstates;k++)
		    {
		      y[j][k]=x[j][k];
		      x[j][k]=0;
		    }
		}
	      for(j=0;j<Qnz;j++)
		{
		  x[0][fromQ[j]]+=Pi_stoc[Pnz+j];
		}
	      for(i=0;i<Nobs;i++)
		{
		  for(j=0;j<Pnz;j++)
		    {
		      x[i][fromP[j]]+=Pi_stoc[j]*y[i][toP[j]];
		    }
		  if(i>0)
		    {
		      for(j=0;j<Qnz;j++)
			{
			  x[i][fromQ[j]]+=Pi_stoc[Pnz+j]*y[i-1][toQ[j]];
			}
		    }
		}
	    }
	  delete[] Pi_stoc;
	  for(j=0;j<nstates;j++)
	    {
	      z[j]=x[Nobs-1][j];
	    }

	  double pvalue=0;
	  double * mu= new double[nbst];

	  //Initial law: X_0 ~ Pi_0 (order 0), X_0..X_{k-1} ~ stationary law of Pi_{(k-1)/n} (order k)
	  if(order==0)
	    {
	      int i;
	      for (i=0;i<nbst;i++)
		{
		  mu[i]=DMM->Pi(0,0,i);
		}	 
	    }
	  else
	    {
	      int i,j;
	      int nbc=alphabet_size;
	      int nbl= int(pow(double(alphabet_size),order));
	      Markov Pi_t(alphabet_size,order);
	      for(i=0;i<nbl;i++)
		{
		  for(j=0;j<nbc;j++)
		    {
		      Pi_t(j+nbc*i)=DMM->Pi(order-1,i,j); // DRIMM 2.8.2 (2.8.1: Pi_0)
		    }
		}
	      Pi_t.compute_stat_law(true);
	      for(i=0;i<nbst;i++)
		{
		  mu[i]=Pi_t.Mu(i);
		}
	    }

	  for(i=0;i<nbst;i++)
	    { 
	      pvalue+=mu[i]*z[startcode[i]];
	    }   
	  cout<<" "<< -log(pvalue)/log(10);
	  cout<<" "<<pvalue<<endl;

	  delete[] x[0];
	  delete[] y[0];
	  delete[] x;
	  delete[] y;
	  delete[] z;
	  delete[] mu;
	}
    }
  //++++++++++++++++++++
  //
  //  underrepresented
  //
  //++++++++++++++++++++

  else
    {
      //Initialization of x, y, z, mu.
      double ** x= new double* [Nobs+1];
      x[0]= new double[(Nobs+1)*nstates];

      double ** y= new double* [Nobs+1];
      y[0]= new double[(Nobs+1)*nstates];

      for (i=1; i<Nobs+1; i++)
	{
	  x[i] = x[i-1]+ nstates;
	  y[i] = y[i-1]+ nstates;
	} 
      for (i=0; i<Nobs+1; i++)
	{
	  for(j=0;j<nstates;j++)
	    {
	      x[i][j]=1;
	      y[i][j]=0;
	    }
	}

      /******************/
      /*** Main loop  ***/
      /******************/
      int n=sequence_size;
      // x[r][s] = P(at most r occurrences in X_{t+1}..X_n | state s at t)
      for(t=n;t>=order;t--)
	{	 
	  //Stock of Pi_t.
	  int tstoc=Pnz+Qnz;
	  double * Pi_stoc= new double [tstoc];
	  for(j=0;j<Pnz;j++)
	    {
	      Pi_stoc[j]=DMM->Pi(t,contentP[j]);
	    }
	  for(j=Pnz;j<tstoc;j++)
	    {
	      Pi_stoc[j]=DMM->Pi(t,contentQ[j-Pnz]);
	    }
	      
	  for(j=0;j<Nobs+1;j++)
	    {
	      for(k=0;k<nstates;k++)
		{
		  y[j][k]=x[j][k];
		}
	    }
	  //x[i]=0 for the product of matrices
	  for(j=0;j<Nobs+1;j++)
	    {
	      for(k=0;k<nstates;k++)
		{
		  x[j][k]=0;
		}
	    }
	  for(j=0;j<Pnz;j++)
	    {
	      x[0][fromP[j]]+=Pi_stoc[j]*y[0][toP[j]];
	    }
	  for(i=1;i<Nobs+1;i++)
	    {
	      for(j=0;j<Pnz;j++)
		{
		  x[i][fromP[j]]+=Pi_stoc[j]*y[i][toP[j]];
		}
	      for(j=0;j<Qnz;j++)
		{
		  x[i][fromQ[j]]+=Pi_stoc[Pnz+j]*y[i-1][toQ[j]];
		}
	    }
	  delete[] Pi_stoc;
	}

      double pvalue=0;
      double * mu= new double[nbst];


      //Initial law: X_0 ~ Pi_0 (order 0), X_0..X_{k-1} ~ stationary law of Pi_{(k-1)/n} (order k)
      if(order==0)
	{
	  int i;
	  for (i=0;i<nbst;i++)
	    {
	      mu[i]=DMM->Pi(0,0,i);
	    }	 
	}
      else
	{
	  int i,j;
	  int nbc=alphabet_size;
	  int nbl= int(pow(double(alphabet_size),order));
	  Markov Pi_t(alphabet_size,order);
	  for(i=0;i<nbl;i++)
	    {
	      for(j=0;j<nbc;j++)
		{
		  Pi_t(j+nbc*i)=DMM->Pi(order-1,i,j); // DRIMM 2.8.2 (2.8.1: Pi_0)
		}
	    }
	  Pi_t.compute_stat_law(true);
	  for(i=0;i<nbst;i++)
	    {
	      mu[i]=Pi_t.Mu(i);
	    }
	}
	      
      for(i=0;i<nbst;i++)
	{  
	  pvalue+=mu[i]*x[Nobs][startcode[i]];
	}   
      cout<<" "<< log(pvalue)/log(10);
      cout<<" "<< pvalue<<endl;
    
      delete[] x[0];
      delete[] y[0];
      delete[] x;
      delete[] y;	     
      delete[] mu;
    }
  delete[] dataP;
  delete[] dataQ;
  delete[] startcode;
  delete DMM;
    
  return 0;
}        

  

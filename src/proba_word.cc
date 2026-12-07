/* proba_word.cc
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

// Commentary in the shell
int VERBOSE = 1;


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
  char  * alphabet_file=NULL  ;  
  //Config file (Drifting_Markov)
  char * config_file=NULL;
  //Positions
  int pos=-1;
  long in;
  long out;
  short g_in=-1;
  short g_out=-1;

  int h=-1;
  long i;
 
  while (num_arg < argc)
    {
      if ((strcmp (argv[num_arg], "-w") == 0) && (num_arg + 1 < argc))
	{
	  num_arg++ ;
	  word= argv[num_arg] ;
	  num_arg++ ;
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
	    if (strcmp (argv[num_arg], "-pos") == 0)
	      {
		pos=1;
		num_arg++;
		if(num_arg  < argc && is_number(argv[num_arg]) )
		  {
		    in = atol(argv[num_arg]);
		    g_in=1;
		    num_arg++ ;
		  }
		else
		  {
		    cerr <<  "Unable to read -pos <in>0> " << endl;
		    exit(1);		
		  }
		if(num_arg  < argc && is_number(argv[num_arg]) )
		  {
		    out = atol(argv[num_arg]);
		    g_out=1;
		    num_arg++;
		  }
		else
		  {
		    cerr <<  "Unable to read -pos <out>0> " << endl;
		    exit(1);		
		  }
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
		  cerr<<"PROBAword is part of DRIMM v" PACKAGE_VERSION<<endl<<endl;
		  cerr << "WAY TO DO : "<< argv[0]<<endl
		       << " -w <word>"<<endl
		       << " -a <alphabet_file>"<<endl
		       << " -cf <config_file>"<<endl
		       << " [-pos <in> <out>]"<<endl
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

      cout<<"PROBAword is part of DRIMM v" PACKAGE_VERSION<<endl<<endl;
      
      cout<<"Use 0: PROBAword -h"
	  <<endl<<endl;
      
      cout<<"Use 1: PROBAword"<<endl
	  << " -w <word>"<<endl
	  << " -a <alphabet_file>"<<endl
	  << " -cf <config_file>"<<endl
	  << " [-pos <in> <out>]"<<endl
	  << " [-h]" 
	  <<endl<<endl;

      cout<<"=============================================================================="<<endl;
      cout<<"                                PROBA                                         "<<endl;
      cout<<"=============================================================================="<<endl;
      cout<<endl;
      cout<<"This program is dedicaced to the computation, at each position in the sequence,"<<endl;
      cout<<"of the probability of a word according to a Drifting Markov Model (DMM)"<<endl; 
      cout<<endl<<endl;
      
      cout<<"There is one way to use the program :"<<endl;
      cout<<"Use 1: DMM is given in a model file"<<endl<<endl;

      cout<< " -w <word>                        A word." <<endl;
      cout<< " -a <alphabet_file>               A file describing the alphabet to use." <<endl;
      cout<< " -cf <config_file>                DMM is given by the <config_file> (Use 2)."<<endl;
      cout<< " [-pos <in> <out>]                Compute the probabilities of the word for positions in to out"<<endl;
      cout<< "                                  (0 <= in <= out <= L-w, L = n+1 = sequence size of the model, w = size of <word>;"<<endl;
      cout<< "                                  default: all the positions 0 .. L-w)"<<endl;
      cout<< " -h                               Print this help." <<endl;
      cout<<endl<<endl;
      return (h==1) ? 0 : 1; // -h: success; no argument: usage error (DRIMM 2.8)
    }


  int error=0;
  if (word == NULL)
    {
      cerr<<" Argument is missing : -w <words> ?"<<endl;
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
  if ((pos==1)&&((g_in<0)||(g_out<0)))
    {
      cerr<<" Argument is bad defined : -pos <in> <out> ? "<<endl;
      error=1;
    }
  if ((pos==1)&&(in>out))
    {
      cerr<<" Argument is bad defined : -pos <in> <out> ? (in > out)"<<endl;
      error=1;
    }
  if (error == 1)
    {
      cerr<<" PROBAword -h for help."<<endl;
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
 
  //The model gives the laws of the letters at positions 0 .. n (n = DMM->length(),
  //sequence size - 1): the words of size w start at positions 0 .. n+1-w
  Word mot(word,alphabet_file);
  int word_size=mot.length();
  long last = DMM->length() + 1 - word_size;
  double proba;

  if (last < 0)
    {
      cerr<<"Error: the word "<<word<<" (size "<<word_size<<") is longer than the sequence of the model (size "
	  <<DMM->length()+1<<")."<<endl;
      delete DMM;
      return 1;
    }
  if ((pos==1)&&((in<0)||(out>last)))
    {
      cerr<<"Error: -pos "<<in<<" "<<out<<": the positions of the word "<<word<<" (size "<<word_size
	  <<") in the sequence of the model (size "<<DMM->length()+1<<") are 0 .. "<<last
	  <<" (<out> must be at most "<<last<<")."<<endl;
      delete DMM;
      return 1;
    }
  long first=0;
  if (pos==1)
    {
      first=in;
      last=out;
    }

  string fout = string(word) + ".out";
  ofstream pr(fout.c_str());
  if (!pr.good())
    {
      cerr<<"Unable to open file "<<fout<<endl;
      delete DMM;
      return 1;
    }
  if(VERBOSE)
    {
      cout<<"Output file: "<<fout<<endl;
    }
  ContextLaw context(*DMM); //exact law of the context, propagated along the positions
  for (i=first;i<=last;i++)
    {
      proba=mot.proba(i,context);
      pr<<i<<" "<<proba<<endl;
    }
  pr.close(); 
  
  delete DMM;
  return 0;
}

/* proba_length.cc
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

///////////////////
// MAIN FUNCTION // 
///////////////////

//===========================================================================================

int main(int argc, char *argv[]) 
{     
  //Number of parameters in the command line
  int  num_arg=1 ; 
  //Sequences file
  char  * sequences_file=NULL  ;
  //Alphabet file
  char  * alphabet_file=NULL  ;  
  //Config file 
  char * config_file=NULL;
  //Base name for all output files.
  char  * output_file=NULL  ;
  //Positions
  int pos=-1;
  long in;
  long out;
  short g_in=-1;
  short g_out=-1;
  int size=0;
  int h=-1;
  int i,k;
  
  while (num_arg < argc)
    {
      if ((strcmp (argv[num_arg], "-w") == 0) && (num_arg + 1 < argc))
	{
	  num_arg++ ;
	  if(num_arg  < argc && is_number(argv[num_arg]) )
	    {
	      size= atoi(argv[num_arg]); 
	      num_arg++ ;
	    }
	  else
	    {
	      cerr <<  "Unable to read -w <word_size> " << endl;
	      exit(-1);		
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
	      exit(-1);
	    }
	    testfile.close();
	    num_arg++ ;
	  } 
	else 
	  if (strcmp (argv[num_arg], "-s") == 0)
	    {
	      num_arg++ ;
	      sequences_file= argv[num_arg] ;
	      ifstream testfile(sequences_file);
	      if (!testfile.good()) {
		cerr <<  "Unable to open file " << sequences_file << endl;
		exit(-1);
	      }
	      testfile.close();
	      num_arg++ ;
	    }   
	  else 
	    if (strcmp (argv[num_arg], "-out") == 0)
	      {
		num_arg++ ;
		output_file= argv[num_arg] ;
		ofstream testfile(output_file);
		if (!testfile.good()) {
		  cerr <<  "Unable to open file " << output_file << endl;
		  exit(-1);
		}
		testfile.close();
		unlink(output_file);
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
		    exit(-1);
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
			in = atoi(argv[num_arg]);
			g_in=1;
			num_arg++ ;
		      }
		    else
		      {
			cerr <<  "Unable to read -pos <in>0> " << endl;
			exit(-1);		
		      }
		    if(num_arg  < argc && is_number(argv[num_arg]) )
		      {
			out = atoi(argv[num_arg]);
			g_out=1;
			num_arg++;
		      }
		    else
		      {
			cerr <<  "Unable to read -pos <out>0> " << endl;
			exit(-1);		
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
		      cerr<<"PROBAlength is part of DRIMM v2.5"<<endl<<endl;
		      cerr << "WAY TO DO : "<< argv[0] <<endl
			   << " -w <word_size>"<<endl
			   << " -a <alphabet_file>"<<endl
			   << " -s <sequences_file>"<<endl
			   << " -cf <config_file>"<<endl
			   << " -out <basename>"<<endl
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

      cout<<"PROBAlength is part of DRIMM v2.5"<<endl<<endl;
   
      cout<<"Use 0: PROBAlength -h"
	  <<endl<<endl;
      
      cout<<"Use 1: PROBAlength"<<endl
	  << " -w <word_size>"<<endl
	  << " -a <alphabet_file>"<<endl
	  << " -s <sequences_file>" <<endl
	  << " -cf <config_file>"<<endl
	  << " -out <basename>"<<endl
	  << " [-pos <in> <out>]"<<endl
	  << " [-h]" 
	  <<endl<<endl;

      cout<<"=============================================================================="<<endl;
      cout<<"                                PROBA                                         "<<endl;
      cout<<"=============================================================================="<<endl;
      cout<<endl;
      cout<<"This program is dedicaced to the computation, at each position of the sequence"<<endl; 
      cout<<"of the probability of appearance of the word of size <word_size> who appears at this position,"<<endl;
      cout<<"according to a Drifting Markov Model (DMM)"<<endl; 
      cout<<endl<<endl;
      
      cout<<"There is one way to use the program :"<<endl;
      cout<<"Use 1: DMM is given in a model file"<<endl<<endl;
      cout<< " -w <word_size>                   Size of word." <<endl;
      cout<< " -a <alphabet_file>               A file describing the alphabet to use." <<endl;
      cout<< " -s <sequences_file>              A file containing sequences. One model for all sequences."<<endl;
      cout<< " -cf <config_file>                DMM is given by the <config_file>."<<endl;
      cout<< " -out <basename>                  Basename for all output files"<<endl;
      cout<< " [-pos <in> <out>]                Compute the probabilities of the word for positions in to out"<<endl;
      cout<< " -h                               Print this help." <<endl;
      cout<<endl<<endl;
      return 1;
    }


  int error=0;
  if (size == 0)
    {
      cerr<<" Argument is missing : -w <size> ?"<<endl;
      error=1;
    }
  if (alphabet_file == NULL)
    {
      cerr<<" Argument is missing : -a <alphabet_file> ? "<<endl;
      error=1;
    }
  if (sequences_file == NULL)
    {
      cerr<<" Argument is missing : -s <sequences_file> ? "<<endl;
      error=1;
    }
  if (config_file==NULL)
    {
      cerr<<" Argument is missing : -cf <config_file> ? "<<endl;
      error=1;
    }
  if (output_file==NULL)
    {
      cerr<<" Argument is missing : -out <basename> ?"<<endl;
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
      cerr<<" PROBAlength -h for help."<<endl;
      return 1;
    }

  //=========//
  // Program //
  //=========//

  Translator alpha(alphabet_file);

  //One model for all sequences
  Drifting_Markov * DMM;
     
  //========================================
  //Construction of a DMM by a model file
  ifstream mf(config_file);
  int method;
  mf>>method;
  mf.close();
 
  if(method==0)
    {
      DMM = new Polynomial(config_file); 
    }	
  if(method==4)
    {
      DMM = new Polynomial_M(config_file); 
    }	
  if(method==5)
    {
      DMM = new Softmax_M(config_file); 
    }	
  if(method==1)
    {
      DMM = new Splines_M(config_file);	
    }
  if(method==2)
    {
      DMM = new Splines_H(config_file);
    }
  if(method==3)
    {
      DMM = new Splines(config_file);
    }

  //========================================

  short order=DMM->order();
  int sequence_size= DMM->length();
  long t = sequence_size-size;
  double proba;
  string word;
  const char * cword;


  //Result file
  
  // ostringstream oss;
  // oss<< output_file <<".probalength_"<<size<<".out";
  // oss<< output_file <<".pl"<<size<<".out";
  /// const char * result=oss.str().c_str();
  
  string s = to_string(size);
  const char * sizechar = s.c_str();
  char result[strlen(output_file) + strlen(".probalength_") +strlen(sizechar) + strlen(".out")];
  strcpy(result,output_file);
  strcat(result,".probalength_");
  strcat(result,sizechar);
  strcat(result,".out");
  
  ofstream pr(result);
  
  if(VERBOSE)
    {
      cout<<"Output file: "<< output_file <<".probalength_"<<size<<".out"<<endl;
    }

  //Loop on sequences
  const SequenceSet seqset(sequences_file, alphabet_file, order);
  int nbs=seqset.tell_nb_sequence();
  for(k=0;k<nbs;k++)
    {
      pr<<">Sequence "<<k<<endl;
      if (pos==1)
	{
	  for(i=in;(long)(i)<in+size;i++)
	    {
	      word=word+alpha.int_to_str(seqset(k).tell_int(i));		     
	    }	
	  for (i=in;(long)(i)<out+1;i++)
	    {
	      cword=word.c_str();
	      Word mot(cword,alphabet_file);
	      proba=mot.proba(i,*DMM);
	      pr<<i<<" "<<word<<" "<<proba<<endl;
	      word=word.substr(1,size-1);
	      word=word+alpha.int_to_str(seqset(k).tell_int(i+size));		      	
	    }
	}
      else
	{ 
	  for(i=0;i<size;i++)
	    {
	      word=word+alpha.int_to_str(seqset(k).tell_int(i));		     
	    }	
	  for (i=0;(long)(i)<t;i++)
	    {
	      cword=word.c_str();
	      Word mot(cword,alphabet_file);
	      proba=mot.proba(i,*DMM);
	      pr<<i<<" "<<word<<" "<<proba<<endl;
	      word=word.substr(1,size-1);
	      word=word+alpha.int_to_str(seqset(k).tell_int(i+size));		      	
	    }
	}
    } 
  pr.close();
  
  delete DMM;
  return 1;
}

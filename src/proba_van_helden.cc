#include "Drifting_Markov.h"
#include "Polynomial.h"
#include "Splines.h"
#include "Splines_M.h"
#include "Splines_H.h"
#include "Word.h"

// Commentary in the shell
int VERBOSE = 0;


//===========================================================================================
//===========================================================================================

///////////////////
// MAIN FUNCTION // 
///////////////////

//===========================================================================================

int main(int argc, char *argv[]) 
{     
  //Number of parameters in the command line
  int     num_arg=1 ; 
  //Sequence file
  char  * sequence_file=NULL  ;
  //Sequence file (mean)
  char  * sequence_mean_file=NULL  ;
  //Alphabet file
  char  * alphabet_file=NULL  ;  
  //Result file
  char * result_file=NULL;
  //Config file (Pour une Polynomial)
  char * config_file=NULL;
  //order of the Markov model
  short order = -1;
  short g_order=-1;
  //degree of the polynom
  short degree = -1;
  short g_degree = -1;
  //Config file?
  int cf=0;
  //Positions
  int pos=-1;
  unsigned long in;
  unsigned long out;
  short g_in=-1;
  short g_out=-1;
  short sm=0;
  int size=0;
  int h=-1;
  int i,j,k;

  while (num_arg < argc)
    {
      if ((strcmp (argv[num_arg], "-w") == 0) && (num_arg + 1 < argc))
	{
	  num_arg++ ;
	  size= atoi(argv[num_arg]) ;
	  num_arg++ ;
	} 
      else
	if (strcmp (argv[num_arg], "-o") == 0)
	  {
	    num_arg++ ;
	    order= atoi(argv[num_arg]); 
	    g_order=1;
	    num_arg++ ;
	  }  
	else
	  if (strcmp (argv[num_arg], "-d") == 0)
	    {
	      num_arg++ ;
	      degree= atoi(argv[num_arg]);
	      g_degree=1; 
	      num_arg++ ;
	    } 
	  else 
	    if (strcmp (argv[num_arg], "-a") == 0)
	      {
		num_arg++ ;
		alphabet_file= argv[num_arg] ;
		num_arg++ ;
	      } 
	    else 
	      if (strcmp (argv[num_arg], "-s") == 0)
		{
		  num_arg++ ;
		  sequence_file= argv[num_arg] ;
		  num_arg++ ;
		}   
	      else 
	      if (strcmp (argv[num_arg], "-sm") == 0)
		{
		  num_arg++ ;
		  sm=1;
		  sequence_mean_file= argv[num_arg] ;
		  num_arg++ ;
		}   		
	      else 
		if (strcmp (argv[num_arg], "-cf") == 0)
		  {
		    num_arg++ ;
		    config_file= argv[num_arg] ;
		    cf=1;
		    num_arg++ ;
		  } 
		else
		  if (strcmp (argv[num_arg], "-pos") == 0)
		    {
		      pos=1;
		      num_arg++ ;
		      in= atoi(argv[num_arg]); 
		      g_in=1;
		      num_arg++ ;
		      out= atoi(argv[num_arg]); 
		      g_out=1;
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
			cerr<<"\x1b[001;031m#######################\x1b[000m"<<endl
			    <<"\x1b[001;031m##### BAD OPTIONS #####\x1b[000m"<<endl
			    <<"\x1b[001;031m#######################\x1b[000m"<<endl
			    <<endl;
			cerr << "Way to do : "<< argv[0]
			     << " -w <word_size>"
			     << " -o <order>=0>"
			     << " -d <degree>=0>"
			     << " -a <alphabet_file>"
			     << " -s <sequence_file>"
			     << " -sm <sequence_mean_file>"
			     << " [-pos <in> <out>]"
			     << " [-h]"			  	
			     << endl<<endl;
			cerr << "Or : "<< argv[0]
			     << " -w <word_size>"
			     << " -a <alphabet_file>"
			     << " -s <sequence_file>"
			     << " -sm <sequence_mean_file>"
			     << " -cf <config_file>"
			     << " [-pos <in> <out>]"
			     << " [-h]"
			     << endl<<endl;
			return 1;
		      }
    }
 


  if((h==1)||(num_arg==1))
    {
      cout<<endl;
      cout<<"\x1b[001;031m##############################################################\x1b[000m"
	  <<endl
	  <<"\x1b[001;031m##########################          ##########################\x1b[000m"
	  <<endl
	  <<"\x1b[001;031m##########################   HELP   ##########################\x1b[000m"
	  <<endl
	  <<"\x1b[001;031m##########################          ##########################\x1b[000m"
	  <<endl
	  <<"\x1b[001;031m##############################################################\x1b[000m"
	  <<endl
	  <<endl;

      cout<<"Use 0:\x1b[001m PROBA -h\x1b[000m"
	  <<endl<<endl;

      cout<<"Use 1:\x1b[001m PROBA"
	  << " -w <word_size>"
	  << " -o <order>=0>"
	  << " -d <degree>=0>"
	  << " -a <alphabet_file>"
	  << " -s <sequence_file>"
	  << " -sm <sequence_mean_file>"
	  << " [-pos <in> <out>]"
	  << " [-h]\x1b[000m" 
	  <<endl<<endl;
      
      cout<<"Use 2:\x1b[001m PROBA"
	  << " -w <word_size>"
	  << " -a <alphabet_file>"
	  << " -s <sequence_file>" 
	  << " -sm <sequence_mean_file>"
	  << " -cf <config_file>"
	  << " [-pos <in> <out>]"
	  << " [-h]\x1b[000m" 
	  <<endl<<endl;

      cout<<"=============================================================================="<<endl;
      cout<<"                                PROBA                                         "<<endl;
      cout<<"=============================================================================="<<endl;
      cout<<endl;
      cout<<"This program is dedicaced to the computation of the probability of a word"<<endl;
      cout<<"according to a  Drifting Markov Model (DMM)"<<endl; 
      cout<<endl<<endl;
      
      cout<<"\x1b[001mThere is two ways to use the program :\x1b[000m"<<endl;
      cout<<"Use 1: DMM is estimated on a sequence"<<endl;
      cout<<"Use 2: DMM is given in a model file"<<endl<<endl;

      cout<< " -w <word_size>                   Size of word." <<endl;
      cout<< " -a <alphabet_file>               A file describing the alphabet to use." <<endl;
      cout<< " -d <degree>=0>                   Degree of the DMM (Use 1)."<<endl;
      cout<< " -o <order>=0>                    Order of the DMM (Use 1)."<<endl;
      cout<< " -s <sequence_file>               A file containing sequences. Models are estimated separately."<<endl;
      cout<< " -sm <sequence_mean_file>         A file containing sequences. A 'mean'-model is estimated."<<endl;
      cout<< " -cf <config_file>                DMM is given by the <config_file> (Use 2)."<<endl;
      cout<< " [-pos <in> <out>]                Compute the probabilities of the word for positions in to out"<<endl;
      cout<< " -h                               Print this help." <<endl;
      cout<<endl<<endl;
      return 1;
    }


  int error=0;
  if (size == 0)
    {
      cerr<<"-w <size> ?"<<endl;
      error=1;
    }
  if ((cf==0)&&(order < 0))
    {
      cerr<<"-o <order>=0> ?"<<endl;
      error=1;
    }
  if ((cf==0)&&(degree < 0))
    {
      cerr<<"-d <degree>=0> ?"<<endl;
      error=1;
    }  
  if ((cf==1)&&(g_order==1))
    {
      cerr<<"-o <order>=0> useless : in config_file"<<endl;
      error=1;
    }
  if ((cf==1)&&(g_degree==1))
    {
      cerr<<"-d <degree>=0> useless : in config_file"<<endl;
      error=1;
    }
  if (alphabet_file == NULL)
    {
      cerr<<"-a <alphabet_file> ? "<<endl;
      error=1;
    }
  if ((sequence_file == NULL) && (config_file==NULL) && (sequence_mean_file==NULL))
    {
      cerr<<"-s <sequence_file> ? -sm <sequence_mean_file> ? -cf <config_file> ? "<<endl;
      error=1;
    }
  if ((pos==1)&&((g_in<0)||(g_out<0)))
    {
      cerr<<"-pos <in> <out> ? "<<endl;
      error=1;
    }
  if ((pos==1)&&(in>out))
    {
      cerr<<"-pos <in> <out> ? (in > out)"<<endl;
      error=1;
    }
  if (error == 1)
    {
      cerr<<endl;
      cerr<<"Error..."<<endl<<endl;;
      return 1;
    }

  //=========//
  // Program //
  //=========//

  Translator alpha(alphabet_file);

  if(cf==0)
    {
      if(sm==1)
 	{
 	  const SequenceSet seqset(sequence_mean_file, alphabet_file, order);
 	  int nbs=seqset.tell_nb_sequence();
 	  int nbs2;

 	  //Checking sequence sizes
 	  int s=seqset(0).tell_length();
 	  int same=1;	 
 	  for(i=1;i<nbs;i++)
 	    {
 	      same+=(seqset(i).tell_length()==s);
 	    }
 	  if (same!=nbs)
 	    {
 	      cerr<<"Séquences de tailles différentes dans le fichier <sequence_mean_file>."<<endl;
 	      return 1;
 	    }

	  //Estimation of a DMM on all the sequence
 	  Polynomial DMM(seqset, degree, false, false); 
 
	  int sequence_size= DMM.length(); 	  
 	  int alphabet_size= alpha.tell_alphabet_size();	  
 	  unsigned long t = sequence_size-size;
 	  double proba;
 	  ofstream pr;	  
	  string word;
	  const char * cword; 
	  pr.open("proba.out");

	  //Loop on sequences
	  for(k=0;k<nbs;k++)
 	    {	       
	      pr<<">Sequence "<<k<<endl;
 	      if (pos==1)
 		{
 		  for(i=in;i<in+size;i++)
 		    {
		      word=word+alpha.int_to_str(seqset(k).tell_int(i));		     
 		    }	
		  for (i=in;i<out+1;i++)
		    {
		      cword=word.c_str();
		      Word mot(cword,alphabet_file);
		      proba=mot.proba(i,DMM);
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
		  for (i=0;i<t;i++)
		    {
		      cword=word.c_str();
		      Word mot(cword,alphabet_file);
		      proba=mot.proba(i,DMM);
		      pr<<i<<" "<<word<<" "<<proba<<endl;
		      word=word.substr(1,size-1);
		      word=word+alpha.int_to_str(seqset(k).tell_int(i+size));		      	
		    }
		}
	    } 
	  pr.close();
	}
      else
	{
 	  const SequenceSet seq(sequence_file, alphabet_file, order);
 	  int nbs=seq.tell_nb_sequence();
	  ofstream pr;
	  pr.open("proba.out");
	  
	  //Loop on sequences
 	  for(k=0;k<nbs;k++)
 	    {	       
	      Polynomial DMM(seq(k), degree, false, false); 

	      int sequence_size= DMM.length();	      
	      int alphabet_size= alpha.tell_alphabet_size();	 
	      unsigned long t = sequence_size-size;
	      double proba;
	      string word;
	      const char * cword;
	  
	      pr<<">Sequence "<<k<<endl;
	      if (pos==1)
		{	    
		  for(i=in;i<in+size;i++)
		    {
		      word=word+alpha.int_to_str(seq(k).tell_int(i));		     
		    }	
		  for (i=in;i<out+1;i++)
		    {
		      cword=word.c_str();
		      Word mot(cword,alphabet_file);
		      proba=mot.proba(i,DMM);
		      pr<<i<<" "<<word<<" "<<proba<<endl;
		      word=word.substr(1,size-1);
		      word=word+alpha.int_to_str(seq(k).tell_int(i+size));		      	
		    }
		}
	      else
		{ 
		  for(i=0;i<size;i++)
		    {
		      word=word+alpha.int_to_str(seq(k).tell_int(i));		     
		    }	
		  for (i=0;i<t;i++)
		    {
		      cword=word.c_str();
		      Word mot(cword,alphabet_file);
		      proba=mot.proba(i,DMM);
		      pr<<i<<" "<<word<<" "<<proba<<endl;
		      word=word.substr(1,size-1);
		      word=word+alpha.int_to_str(seq(k).tell_int(i+size));		      	
		    }
		}
	    }
 	  pr.close();
	}
    }
  else
    {

      if(sm==1)
 	{
 	  const SequenceSet seqset(sequence_mean_file, alphabet_file, order);
 	  int nbs=seqset.tell_nb_sequence();
 	  int nbs2;

 	  //Checking sequence sizes
 	  int s=seqset(0).tell_length();
 	  int same=1;	 
 	  for(i=1;i<nbs;i++)
 	    {
 	      same+=(seqset(i).tell_length()==s);
 	    }
 	  if (same!=nbs)
 	    {
 	      cerr<<"Sequences of <sequence_mean_file> have not the same size."<<endl;
 	      return 1;
 	    }
 	  Polynomial DMM(config_file); 
 	  order=DMM.order();
 
 	  int sequence_size= DMM.length(); 	 
 	  int alphabet_size= alpha.tell_alphabet_size();
 	  unsigned long t = sequence_size-size;
 	  double proba;
 	  ofstream pr;      
 	  string word;
	  const char * cword;
	  
	  pr.open("proba.out");
 	  //Boucle sur les séquences
 	  for(k=0;k<nbs;k++)
 	    {
   	      pr<<">Sequence "<<k<<endl;

 	      if (pos==1)
 		{
		  for(i=in;i<in+size;i++)
 		    {
		      word=word+alpha.int_to_str(seqset(k).tell_int(i));		     
 		    }	
		  for (i=in;i<out+1;i++)
		    {
		      cword=word.c_str();
		      Word mot(cword,alphabet_file);
		      proba=mot.proba(i,DMM);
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
		  for (i=0;i<t;i++)
		    {
		      cword=word.c_str();
		      Word mot(cword,alphabet_file);
		      proba=mot.proba(i,DMM);
		      pr<<i<<" "<<word<<" "<<proba<<endl;
		      word=word.substr(1,size-1);
		      word=word+alpha.int_to_str(seqset(k).tell_int(i+size));		      	
		    }
 		}
	    } 
	  pr.close();
 	}
      else
 	{
 	  const SequenceSet seq(sequence_file, alphabet_file, order);
	  int nbs=seq.tell_nb_sequence();

	  ofstream pr;
	  pr.open("proba.out"); 	
	  //Loop on sequences
 	  for(k=0;k<nbs;k++)
 	    {	       
	      Polynomial DMM(config_file); 
	      order=DMM.order();
	
	      int sequence_size= DMM.length();	      
	      int alphabet_size= alpha.tell_alphabet_size();  
	      unsigned long t = sequence_size-size;
	      double proba;	    
	      string word;
	      const char * cword;

	      pr<<">Sequence "<<k<<endl;
	      if (pos==1)
		{
		  for(i=in;i<in+size;i++)
		    {
		      word=word+alpha.int_to_str(seq(k).tell_int(i));		     
		    }	
		  for (i=in;i<out+1;i++)
		    {
		      cword=word.c_str();
		      Word mot(cword,alphabet_file);
		      proba=mot.proba(i,DMM);
		      pr<<i<<" "<<word<<" "<<proba<<endl;
		      word=word.substr(1,size-1);
		      word=word+alpha.int_to_str(seq(k).tell_int(i+size));		      	
		    }
		}
	      else
		{ 
		  for(i=0;i<size;i++)
		    {
		      word=word+alpha.int_to_str(seq(k).tell_int(i));		     
		    }	
		  for (i=0;i<t;i++)
		    {
		      cword=word.c_str();
		      Word mot(cword,alphabet_file);
		      proba=mot.proba(i,DMM);
		      pr<<i<<" "<<word<<" "<<proba<<endl;
		      word=word.substr(1,size-1);
		      word=word+alpha.int_to_str(seq(k).tell_int(i+size));		      	
		    }	   
		}
	    }
 	  pr.close(); 
 	
	}
    }
  return 1;
}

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
  //Sequence file
  char  * sequence_file=NULL  ;
  //Alphabet file
  char  * alphabet_file=NULL  ;  
  //Result file
  char * result_file=NULL;
  //Config file (Pour une Drifting_Markov)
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

  int h=-1;
  int i;

  while (num_arg < argc)
    {
      if ((strcmp (argv[num_arg], "-w") == 0) && (num_arg + 1 < argc))
	{
	  num_arg++ ;
	  word= argv[num_arg] ;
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
			     << " -w <word>"
			     << " -o <order>=0>"
			     << " -d <degree>=0>"
			     << " -a <alphabet_file>"
			     << " -s <sequence_file>"
			     << " [-pos <in> <out>]"
			     << " [-h]"			  	
			     << endl<<endl;
			cerr << "Or : "<< argv[0]
			     << " -w <word>"
			     << " -a <alphabet_file>"
			     << " -s <sequence_file>"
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
	  << " -w <word>"
	  << " -o <order>=0>"
	  << " -d <degree>=0>"
	  << " -a <alphabet_file>"
	  << " -s <sequence_file>"
	  << " [-pos <in> <out>]"
	  << " [-h]\x1b[000m" 
	  <<endl<<endl;
      
      cout<<"Use 2:\x1b[001m PROBA"
	  << " -w <word>"
	  << " -a <alphabet_file>"
	  << " -s <sequence_file>"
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

      cout<< " -w <word>                        A word." <<endl;
      cout<< " -a <alphabet_file>               A file describing the alphabet to use." <<endl;
      cout<< " -d <degree>=0>                   Degree of the DMM (Use 1)."<<endl;
      cout<< " -o <order>=0>                    Order of the DMM (Use 1)."<<endl;
      cout<< " -s <sequence_file>               A file containing file of sequences."<<endl;
      cout<< " -cf <config_file>                DMM is given by the <config_file> (Use 2)."<<endl;
      cout<< " [-pos <in> <out>]                COmpute the probabilities of the word for positions in to out"<<endl;
      cout<< " -h                               Print this help." <<endl;
      cout<<endl<<endl;
      return 1;
    }


  int error=0;
  if (word == NULL)
    {
      cerr<<"-w <words> ?"<<endl;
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
      cerr<<"-o <order>=0> inutile : dans config_file"<<endl;
      error=1;
    }
  if ((cf==1)&&(g_degree==1))
    {
      cerr<<"-d <degree>=0> inutile : dans config_file"<<endl;
      error=1;
    }
  if (alphabet_file == NULL)
    {
      cerr<<"-a <alphabet_file> ? "<<endl;
      error=1;
    }
  if ((sequence_file == NULL) && (config_file==NULL))
    {
      cerr<<"-s <sequence_file> ? -cf <config_file> ? "<<endl;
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
      cerr<<"Erreur..."<<endl<<endl;;
      return 1;
    }

  //==============//
  // Le programme //
  //==============//

 
  
  Translator alpha(alphabet_file);
      
  if(cf==0)
    {
      const SequenceSet seq(sequence_file, alphabet_file, order);
      Polynomial DMM(seq(0), degree, false, false); 
 
      //Ouverture du fichier de résultats      
      ofstream fr1;
      fr1.open("result.out");
      DMM.printinfo(seq(0),fr1);
      //Fermeture du fichier de résultats
      fr1.close();

      int sequence_size= DMM.length();
      //Taille de l'alphabet
      int alphabet_size= alpha.tell_alphabet_size();
      
      Word mot(word,alphabet_file);
      int word_size=mot.length();
      unsigned long t = sequence_size-word_size;
      double proba;
      ofstream pr;
      
      char fout[word_size+4];
      strcpy(fout,word);
      strcat(fout,".out");

      pr.open(fout);       
      //pr.open("proba.out");
      if (pos==1)
	{
	  for (i=in;i<out+1;i++)
	    {
	      proba=mot.proba(i,DMM);
	      pr<<i<<" "<<proba<<endl;
	    }
	}
      else
	{
	  for (i=0;i<t;i++)
	    {
	      proba=mot.proba(i,DMM);
	      pr<<i<<" "<<proba<<endl;
	    }
	}
	  pr.close();
    }
  else
    {
      Polynomial DMM(config_file); 
      order=DMM.order();
      //Ouverture du fichier de résultats      
      ofstream fr1;
      fr1.open("result.out");
      DMM.printinfo(alpha,fr1);
      //Fermeture du fichier de résultats
      fr1.close();

      int sequence_size= DMM.length();
      //Taille de l'alphabet
      int alphabet_size= alpha.tell_alphabet_size();
     
      Word mot(word,alphabet_file);
      int word_size=mot.length();
      unsigned long t = sequence_size-word_size;
      double proba;
      ofstream pr;
      
      char fout[word_size+4];
      strcpy(fout,word);
      strcat(fout,".out");
     
      pr.open(fout);     
      //pr.open("proba.out"); 
      if (pos==1)
	{
	  for (i=in;i<out+1;i++)
	    {
	      proba=mot.proba(i,DMM);
	      pr<<i<<" "<<proba<<endl;
	    }
	}
      else
	{
	  for (i=0;i<t;i++)
	    {
	      proba=mot.proba(i,DMM);
	      pr<<i<<" "<<proba<<endl;
	    }
	}
      pr.close(); 
    }
}

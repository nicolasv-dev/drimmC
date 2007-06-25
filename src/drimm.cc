#include "Drifting_Markov.h"
#include "Polynomial.h"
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
  //========================================//
  // Back up of the parameters of execution //
  //========================================//
  
  //Number of arguments in the command line
  int     num_arg=1 ; 
  //FIle describing the alphabet (fa).
  char  * alphabet_file=NULL  ;
  //File containing sequences (fs).
  char  * sequence_file=NULL  ; 
  //File containing sequences (fsm).
  char  * sequence_mean_file=NULL  ;
  //File containing sequences for the computation of the log-likelihood
  char  * sequence_file_l=NULL  ;
  //File containing sequences for the computation of AIC
  char  * sequence_file_aic=NULL  ;
  //File containing sequences for the computation of BIC
  char  * sequence_file_bic=NULL  ;
  //+++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  //  Not very beautiful
  //+++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  //File containing sequences for the computation of JNSQ
  //char  * sequence_file_jnsq=NULL  ;
  //+++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  //Configuration file
  char  * model_file=NULL  ;
  //Order and degree
  short order=-1;
  short degree=-1; 
  //Pi_t/n
  int SpM=0;
  int SpH=0;
  int Spl=0;
  int Poly=0;
  //Splines number of segments and methods
  int N=0;
  //Computation of log-likelihood, AIC, BIC, stationary laws?
  int L=0;
  int AIC=0; 
  int BIC=0;
  int JNSQ=0;
  int l=0;
  int aic=0; 
  int bic=0;
  //+++++++++++++
  //int jnsq=0;
  //+++++++++++++
  int law=0;
  int slaw=0; 
  int dist=0;
  int sdist=0;
  int model=0;
  unsigned long in =0;
  unsigned long out=0;

  //Order?
  int ord=0;
  //Degree?
  int deg=0;
  //Number of segments?
  int Ns=0;
  //Pi_t?
  int PI=0;
  //Simulation?
  int simu=0;
  //Output a configuration file?
  int config=0;
  //Mean model?
  int fsm=0;
  //Just to return the size of the sequence
  int NU=0;

  //Help
  int h=0;

  //+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  //HMM (after SHOW without special states (only two states or three states, four...)
  //All the states have the same order
  char  * model_hmm=NULL  ;
  char  * viterbi_hmm=NULL  ;
  int order_hmm=0;
  int etat_hmm=0;
  //+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


  //Parameters checking
  while (num_arg < argc)
    {
      if ((strcmp (argv[num_arg], "-SpM") == 0) && (num_arg + 1 < argc))
	{
	  SpM=1;
	  num_arg++ ;
	} 
      else
	if (strcmp (argv[num_arg], "-SpH") == 0)
	  {
	    SpH=1;
	    num_arg++ ;
	  }  
	else
	  if (strcmp (argv[num_arg], "-Spl") == 0)
	    {
	      Spl=1;
	      num_arg++ ;
	    } 
	  else
	    if (strcmp (argv[num_arg], "-Poly") == 0)
	      {
		Poly=1;
		num_arg++ ;
	      } 
	    else
	      if (strcmp (argv[num_arg], "-fa") == 0)
		{
		  num_arg++ ;
		  alphabet_file= argv[num_arg] ;
		  num_arg++ ;
		} 
	      else 
		if (strcmp (argv[num_arg], "-fs") == 0)
		  {
		    num_arg++ ;
		    sequence_file= argv[num_arg] ;
		    num_arg++ ;
		  } 
		else 
		  if (strcmp (argv[num_arg], "-fsm") == 0)
		    {
		      num_arg++ ;
		      fsm=1;
		      sequence_mean_file= argv[num_arg] ;
		      num_arg++ ;
		    } 
		  else 
		    if (strcmp (argv[num_arg], "-order") == 0)
		      {
			num_arg++ ;
			ord=1;
			order= atoi(argv[num_arg]); 
			num_arg++ ;
		      } 
		    else 
		      if (strcmp (argv[num_arg], "-deg") == 0)
			{
			  num_arg++ ;
			  deg=1;
			  degree= atoi(argv[num_arg]); 
			  num_arg++ ;
			}  
		      else 
			if (strcmp (argv[num_arg], "-N") == 0)
			  {
			    num_arg++ ;
			    Ns=1;
			    N= atoi(argv[num_arg]); 
			    num_arg++ ;
			  } 		 
			else 
			  if (strcmp (argv[num_arg], "-L") == 0)
			    {		  
			      L=1;
			      num_arg++ ;
			    } 
			  else 
			    if (strcmp (argv[num_arg], "-AIC") == 0)
			      {
				AIC=1;
				num_arg++ ;
			      } 
			    else 
			      if (strcmp (argv[num_arg], "-BIC") == 0)
				{
				  BIC=1;
				  num_arg++ ;
				} 	 
			      else 
				if (strcmp (argv[num_arg], "-l") == 0)
				  {		  
				    l=1;
				    num_arg++ ;
				    sequence_file_l= argv[num_arg] ;
				    num_arg++ ;
				  } 
				else 
				  if (strcmp (argv[num_arg], "-aic") == 0)
				    {
				      aic=1;
				      num_arg++ ;
				      sequence_file_aic= argv[num_arg] ;
				      num_arg++ ;
				    } 
				  else 
				    if (strcmp (argv[num_arg], "-bic") == 0)
				      {
					bic=1;
					num_arg++ ;
					sequence_file_bic= argv[num_arg] ;
					num_arg++ ;
				      }  
				    else 
				      if (strcmp (argv[num_arg], "-law") == 0)
					{
					  law=1;
					  num_arg++;
					} 
				      else 
					if (strcmp (argv[num_arg], "-slaw") == 0)
					  {
					    slaw=1;
					    num_arg++;
					    in = atoi(argv[num_arg]);
					    num_arg++ ;
					    out = atoi(argv[num_arg]);
					    num_arg++;
					  } 
					else 
					  if (strcmp (argv[num_arg], "-dist") == 0)
					    {
					      dist=1;
					      num_arg++;
					    } 
					  else 
					    if (strcmp (argv[num_arg], "-sdist") == 0)
					      {
						sdist=1;
						num_arg++;
						in = atoi(argv[num_arg]);
						num_arg++ ;
						out = atoi(argv[num_arg]);
						num_arg++;
					      } 
					    else 
					      if (strcmp (argv[num_arg], "-nv") == 0)
						{
						  VERBOSE=0;
						  num_arg++ ;
						} 
					      else 
						if (strcmp (argv[num_arg], "-NU") == 0)
						  {
						    NU=1;
						    num_arg++ ;
						  }  
						else 
						  if (strcmp (argv[num_arg], "-pi") == 0)
						    {
						      PI=1;
						      num_arg++ ;
						    }  
						  else 
						    if (strcmp (argv[num_arg], "-simu") == 0)
						      {
							simu=1;
							num_arg++ ;
						      }  
						    else 
						      if (strcmp (argv[num_arg], "-cf") == 0)
							{
							  config=1;
							  num_arg++ ;
							}  
						      else 
							if (strcmp (argv[num_arg], "-JNSQ") == 0)
							  {
							    JNSQ=1;
							    num_arg++ ;
							    model_hmm= argv[num_arg] ;
							    num_arg++ ;
							    viterbi_hmm= argv[num_arg] ;
							    num_arg++ ;
							    order_hmm=order;
							    etat_hmm= atoi(argv[num_arg]); 
							    num_arg++ ;
							  } 
							else 
							  if (strcmp (argv[num_arg], "-model") == 0)
							    {
							      model=1;
							      num_arg++ ;
							      model_file= argv[num_arg] ;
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
								cerr << "Way to do : "<< argv[0]
								     << " {-SpM -N <Number of segments>0>"<<endl
								     << " OR -SpH -N <Number of segments>0>"<<endl
								     << " OR -Spl -N <Number of segments>0>"<<endl
								     << " OR -Poly}"<<endl
								     << " -fa <alphabet_file>"<<endl
								     << " {-fs <sequence_file> OR  -fsm <sequence_mean_file>}"<<endl
								     << " -order <order>=0>"<<endl
								     << " {-deg <degree>=0>}"<<endl
								     << " [-L]"
								     << " [-AIC]"
								     << " [-BIC]"
								     << " [-JNSQ <model_hmm> <viterbi_hmm> etat_hmm]"				 
								     << " [-l <sequence_file_l>]"
								     << " [-aic <sequence_file_aic>]"
								     << " [-bic <sequence_file_bic>]"
								     << " [-law]"
								     << " [-slaw <in>0> <out>0>]"
								     << " [-dist]"
								     << " [-sdist <in>0> <out>0>]"
								     << " [-nv]"
								     << " [-pi]"
								     << " [-simu]"
								     << " [-cf]"
								     << " [-h]"
								     << endl 
								     << " or : "<< argv[0]
								     << " -model <model_file>"<<endl
								     << " -fa <alphabet_file>"<<endl
								     << " [-l <sequence_file_l>]"
								     << " [-aic <sequence_file_aic>]"
								     << " [-bic <sequence_file_bic>]"
								     << " [-law]"
								     << " [-slaw <in>0> <out>0>]"
								     << " [-dist]"
								     << " [-sdist <in>0> <out>0>]"
								     << " [-nv]"
								     << " [-pi]"
								     << " [-simu]"
								     << " [-cf]"
								     << " [-h]"							  
								     <<endl;
								return (1) ;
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

      cout<<"Use 0:\x1b[001m DRIMM -h\x1b[000m"
	  <<endl<<endl;

      cout<<"Use 1:\x1b[001m DRIMM"
	  << " {-SpM -N <Number of segments>0>"<<endl
	  << " OR -SpH -N <Number of segments>0>"<<endl
	  << " OR -Spl -N <Number of segments>0>"<<endl
	  << " OR -Poly}"<<endl
	  << " -fa <alphabet_file>"<<endl
	  << " {-fs <sequence_file> OR  -fsm <sequence_mean_file>}"<<endl
	  << " -order <order>=0>"<<endl
	  << " {-deg <degree>=0>}"<<endl
	  << " [-L]"
	  << " [-AIC]"
	  << " [-BIC]"
	  << " [-JNSQ <model_hmm> <viterbi_hmm> etat_hmm]"				 
	  << " [-l <sequence_file_l>]"
	  << " [-aic <sequence_file_aic>]"
	  << " [-bic <sequence_file_bic>]"
	  << " [-law]"
	  << " [-slaw <in>0> <out>0>]"
	  << " [-nv]"
	  << " [-pi]"
	  << " [-simu]"
	  << " [-cf]"
	  << " [-h]\x1b[000m" 
	  <<endl<<endl;
      
      cout<<"Use 2:\x1b[001m DRIMM"
	  << " -model <model_file>"<<endl
	  << " -fa <alphabet_file>"<<endl
	  << " [-l <sequence_file_l>]"
	  << " [-aic <sequence_file_aic>]"
	  << " [-bic <sequence_file_bic>]"
	  << " [-law]"
	  << " [-slaw <in>0> <out>0>]"
	  << " [-nv]"
	  << " [-pi]"
	  << " [-simu]"
	  << " [-cf]"
	  << " [-h]\x1b[000m" 
	  <<endl<<endl;


      cout<<"=============================================================================="<<endl;
      cout<<"                        DRIMM (Drifting Markov Models)                        "<<endl;
      cout<<"=============================================================================="<<endl;
      cout<<endl;
      cout<<"This program is dedicaced to the estimation and the use of";
      cout<<" Drifting Markov Models (DMM)"<<endl; 
      cout<<endl<<endl;
      
      cout<<"\x1b[001mThere is two ways to use the program :\x1b[000m"<<endl;
      cout<<"Use 1: DMM is estimated on a sequence"<<endl;
      cout<<"Use 2: DMM is given in a model file"<<endl<<endl;

      cout<< " -SpM                                         Estimation by splines M."<<endl;
      cout<< "                                              -N must be used."<<endl;
      cout<< " -SpH                                         Estimation by splines H."<<endl;
      cout<< "                                              -N must be used."<<endl;
      cout<< " -Spl                                         Estimation by splines."<<endl;
      cout<< "                                              -N must be used."<<endl;
      cout<< " -Poly                                        Estimation by polynom."<<endl;
      cout<< " -fa <alphabet_file>                          A file describing the alphabet to use." <<endl;
      cout<< " -fs <sequence_file>                          A file containing file of sequences."<<endl;
      cout<< "                                              DMM is estimated on each sequence (Use 1)."<<endl;
      cout<< " -fsm <sequence_mean_file>                    A file containing file of sequences."<<endl;
      cout<< "                                              DMM is estimated as a mean of DDM on each sequence (Use 1)."<<endl;
      cout<< "                                              At least one of -fs or -fsm must be used"<<endl;
      cout<< " -order <order>=0>                            Order of the DMM (Use 1)."<<endl;
      cout<< "                                              Order must be > 0 with -SpM or -SpH."<<endl;
      cout<< " -deg <degree>=0>                             Degree of the DMM (Use 1)."<<endl;
      cout<< "                                              Degree is useless with -SpH and -Spl. Degree is 3."<<endl;
      cout<< " -N <Number of segments>0>                    Number of segments in the case of estimation by splines."<<endl; 
      cout<< " -model <model_file>                          DMM is given by the <model_file> (Use 2)."<<endl;
      cout<< " -L                                           Compute the log-likelihood on the estimated sequences (Use 1)."<<endl;
      cout<< "                                              Can not be used with -fsm"<<endl;
      cout<< " -AIC                                         Compute the AIC on the estimated sequences (Use 1)."<<endl;
      cout<< "                                              Can not be used with -fsm"<<endl;
      cout<< " -BIC                                         Compute the BIC on the estimated sequences (Use 1)."<<endl;
      cout<< "                                              Can not be used with -fsm"<<endl;
      cout<< " -JNSQ <model_hmm> <viterbi_hmm> etat_hmm     Compute the JNSQ on the estimated sequences (Use 1)."<<endl;
      cout<< "                                              Can not be used with -fsm"<<endl;
      cout<< " -l <sequence_file_l>                         Compute the log-likelihood on <sequence_file_l>."<<endl;
      cout<< " -aic <sequence_file_aic>                     Compute the aic on <sequence_file_aic>."<<endl;
      cout<< " -bic <sequence_file_bic>                     Compute the bic on <sequence_file_bic>."<<endl;
      cout<< " -law                                         Compute the stationary law of the DMM."<<endl;
      cout<< "                                              trace_stat_<num>.out is an output containing the stationary law."<<endl;
      cout<< "                                              <num> is an integer designing the number of the sequence."<<endl;
      cout<< " -slaw <in>0> <out>0>                         Compute the stationary law of the DMM between <in> and <out>."<<endl;
      cout<< "                                              trace_stat_segment_<num>.out is an output containing the stationary law."<<endl;
      cout<< "                                              <num> is an integer designing the number of the sequence."<<endl;
      cout<< " -dist                                        Compute distributions of the DMM."<<endl;
      cout<< "                                              trace_dist_<num>.out is an output containing the distributions."<<endl;
      cout<< "                                              <num> is an integer designing the number of the sequence."<<endl;
      cout<< " -sdist <in>0> <out>0>                        Compute the distribution of the DMM between <in> and <out>."<<endl;
      cout<< "                                              trace_dist_segment_<num>.out is an output containing the distributions."<<endl;
      cout<< "                                              <num> is an integer designing the number of the sequence."<<endl;
      cout<< " -nv                                          Mode 'not verbose'."<<endl;
      cout<< " -pi                                          Return files 'Pit_<num>.out' or 'Pit_sm.out' or 'Pit.out'"<<endl; 
      cout<< "                                              containing the matrix Pi_t for all t."<<endl;
      cout<< "                                              <num> is an integer designing the number of the sequence."<<endl; 
      cout<< " -simu                                        Return files 'simulation_<num>.out' or 'simulation_sm.out' or 'simulation.out'"<<endl; 
      cout<< "                                              containing a sequence simulated by the DMM "<<endl;
      cout<< "                                              <num> is an integer designing the number of the sequence."<<endl; 
      cout<< " -cf                                          Output 'config_<num>.out' and 'result_<num>.out' with -fs."<<endl;
      cout<< "                                              Output 'config_sm.out' and 'result_sm.out' with -fsm."<<endl;
      cout<< "                                              Output 'config.out' and 'result.out' with -model."<<endl;
      cout<< "                                              <num> is an integer designing the number of the sequence."<<endl;
      cout<< "                                              Configuration files could be use as <model_file>." <<endl;
      cout<< " -h                                           Print this help." <<endl;
      cout<<endl<<endl;
      return 1;
    }





  //To do nothing
  if(NU==1)
    {
      int error=0;
      if(alphabet_file==NULL)
	{
	  cerr<<" -fa <alphabet_file> ?"<<endl;
	  error=1;
	}
      if((sequence_file==NULL)&&(sequence_mean_file==NULL))	      
	{
	  cerr<<" -fs <sequence_file> ? -fsm <sequence_mean_file> ?"<<endl;
	  error=1;
	}
      if(error==1)
	{
	  cerr<<"DRIMM -h for help."<<endl;
	  return 1;
	}
      const SequenceSet seq(sequence_file, alphabet_file, order);  
      int i,j;
      int nbs=seq.tell_nb_sequence();
      for(j=0;j<nbs;j++)
	{	      	      
	  cout<<"==============="<<endl;
	  cout<<"Sequence = "<<seq(j).tell_seq_name()<<endl;
	  cout<<"Sequence size = "<<seq(j).tell_length()<<endl;
	} 
      return 1;
    }

  // Parameters checking
  int error =0;
  if  ((JNSQ==1) && ((model_hmm==NULL)||(viterbi_hmm==NULL)||(etat_hmm==0)))
    {
      cerr <<" -JNSQ <model_hmm> <viterbi_hmm> etat_hmm ?"<<endl;
      error=1;
    } 

  //Use 2 (Configuration file)
  if (model==1)
    {
      if((Ns=1)||(ord==1)||(deg==1))
	{ 
	  cerr<<" You use a model. Do not use -N or -order or -deg. That is given in model file."<<endl;
	  error=1;
	}
      if (model_file==NULL)
	{
	  cerr<<" -model <model_file> ?"<<endl;
	  error=1;
	}
      if (alphabet_file==NULL)
	{
	  cerr<<" -fa <alphabet_file> ?"<<endl;
	  error=1;
	}
      if ((slaw==1)&&((in==0)||(out==0)))
	{
	  cerr<<" -slaw <in>0> <out>0> ?"<<endl;
	  error=1;
	}
      if ((sdist==1)&&((in==0)||(out==0)))
	{
	  cerr<<" -sdist <in>0> <out>0> ?"<<endl;
	  error=1;
	}
      if((sequence_file_l==NULL)&&(l==1))
	{
	  cerr<<" -l <sequence_file_l> ?"<<endl;
	  error=1;
	}
      if((sequence_file_aic==NULL)&&(aic==1))
	{
	  cerr<<" -aic <sequence_file_aic> ?"<<endl;
	  error=1;
	}
      if((sequence_file_bic==NULL)&&(bic==1))
	{
	  cerr<<" -bic <sequence_file_bic> ?"<<endl;
	  error=1;
	}
      if (L==1)
	{
	  cerr<<" You use a model and not a sequence. Use -l <sequence_file_l>. "<<endl;
	  error=1;
	}
      if (AIC==1)
	{
	  cerr<<" You use a model and not a sequence. Use -aic <sequence_file_aic>. "<<endl;
	  error=1;
	}
      if (BIC==1)
	{
	  cerr<<" You use a model and not a sequence. Use -bic <sequence_file_bic>. "<<endl;
	  error=1;
	}
      if (JNSQ==1)
	{
	  cerr<<" You use a model and not a sequence.";
	  cerr<<endl;
	  error=1;
	}
      if (sequence_file!=NULL)
	{
	  cerr<<" You use a model and not a sequence. Do not use -fs <sequence_file>."<<endl; 
	  error=1;
	}
      if (sequence_mean_file!=NULL)
	{
	  cerr<<" You use a model and not a sequence. Do not use -fsm <sequence_mean_file>."<<endl; 
	  error=1;
	}
    }

  //Use 1 (Estimation of a DMM)
  if (model==0)
    {     
      if((SpM==0)&&(SpH==0)&&(Spl==0)&&(Poly==0))
	{
	  cerr<<" -SpM? -SpH? -Spl -Poly?"<<endl;
	  error=1;
	}
      if (SpM+SpH+Spl+Poly>1)
	{
	  cerr<<" You have to use ONE and only ONE of these: -SpM or -SpH or -Spl or -Poly."<<endl;
	  error=1;
	}
      if(((SpM==1)||(SpH==1)||(Spl==1))&&(N<=0))
	{
	  cerr<<" -N <Number of segments>0>?"<<endl;
	  error=1;
	}
      if((Poly==1)&&(Ns==1))
	{
	  cerr<<" You use Polynomial. -N is useless."<<endl;
	  error=1;
	}
      if (alphabet_file==NULL)
	{
	  cerr<<" -fa <alphabet_file> ?"<<endl;
	  error=1;
	}
      if ((sequence_file==NULL)&&(sequence_mean_file==NULL))
	{
	  cerr<<" -fs <sequence_file> ? -fsm <sequence_mean_file> ?"<<endl;
	  error=1;
	}    
      if (order<0)
	{
	  cerr<<" -order <order>=0> ?"<<endl;	
	  error=1;
	}
      if ((order==0)&&((SpM==1)||(SpH==1)||(Spl==1)))
	{
	  cerr<<" -order <order>0> ?"<<endl;
	  error=1;
	}
      if (((SpM==1)||(Poly==1))&&(degree<0))
	{
	  cerr<<" -deg <degree>=0> ?"<<endl;
	  error=1;
	}        
      if (((Spl==1)||(SpH==1))&&(deg==1))
	{
	  cerr<<" -deg <degree>=0> ?"<<endl;
	  error=1;
	}   
      if ((Spl==1)&&(deg==1))
	{
	  cerr<<" You use Splines. -deg is useless. By default, degree is 3."<<endl;
	  error=1;
	}   
      if ((SpH==1)&&(deg==1))
	{
	  cerr<<" You use Splines_H. -deg is useless. By default, degree is 3."<<endl;
	  error=1;
	}   
      if((degree==0)&&(SpM==1))
	{
	  cerr<<" -deg <degree>0> ?"<<endl;
	  error=1;
	}   
      if ((slaw==1)&&((in<0)||(out<=0)))
	{
	  cerr<<" -slaw <in>0> <out>0> ?"<<endl;
	  error=1;
	}
      if ((sdist==1)&&((in<0)||(out<=0)))
	{
	  cerr<<" -sdist <in>0> <out>0> ?"<<endl;
	  error=1;
	}
      if((sequence_file_l==NULL)&&(l==1))
	{
	  cerr<<" -l <sequence_file_l> ?"<<endl;
	  error=1;
	}
      if((sequence_file_aic==NULL)&&(aic==1))
	{
	  cerr<<" -aic <sequence_file_aic> ?"<<endl;
	  error=1;
	}
      if((sequence_file_bic==NULL)&&(bic==1))
	{
	  cerr<<" -bic <sequence_file_bic> ?"<<endl;
	  error=1;
	}      
      if ((L==1)&&(fsm==1))
	{
	  cerr<<" You use a mean model and not a sequence. Use -l <sequence_file_l>. "<<endl;
	  error=1;
	}
      if ((AIC==1)&&(fsm==1))
	{
	  cerr<<" You use a mean model and not a sequence. Use -aic <sequence_file_aic>. "<<endl;
	  error=1;
	}
      if ((BIC==1)&&(fsm==1))
	{
	  cerr<<" You use a mean model and not a sequence. Use -bic <sequence_file_bic>. "<<endl;
	  error=1;
	}
      if ((JNSQ==1)&&(fsm==1))
	{
	  cerr<<" You use a mean model and not a sequence.";
	  cerr<<endl;
	  error=1;
	}   
    }
  if (error==1)
    {
      cerr<<"DRIMM -h for help."<<endl;
      return 1;
    }

  //=========//
  // Program //
  //=========//
  
  Translator alpha(alphabet_file);
 
  //=========================
  // Sans model_file
  //=========================
  if(model==0)
    {
      //=======================================
      // No mean in sequences of sequence_file
      //=======================================
      if(fsm==0)
	{
	  const SequenceSet seq(sequence_file, alphabet_file, order);  
	  int i,j,k;
	  int nbs=seq.tell_nb_sequence();
	  int nbs2;
	  for(j=0;j<nbs;j++)
	    {
	      if(VERBOSE)
		{
		  cout<<endl;
		  cout<<"==============="<<endl;
		  cout<<" Sequence "<<j+1<<endl;
		  cout<<"==============="<<endl;
		}
	      if(VERBOSE)
		{
		  cout<<endl;
		  cout<<"***************"<<endl;
		  cout<<"*    Data     *"<<endl;
		  cout<<"***************"<<endl<<endl;
		  cout<<"Alphabet = {"<<alpha.int_to_str(0);
		  for(i=1;i<alpha.tell_alphabet_size();i++)
		    {
		      cout<<","<<alpha.int_to_str(i);
		    }
		  cout<<"}"<<endl;
		  cout<<"Sequence = "<<seq(j).tell_seq_name()<<endl;
		  cout<<"Sequence length = "<<seq(j).tell_length()<<endl;
		  cout<<"Order = "<<order<<endl;
		  if ((SpM==1)||(Poly==1))
		    {
		      cout<<"Degree = "<<degree<<endl;
		    }
		  if ((SpH==1)||(Spl==1))
		    {
		      cout<<"Degree = 3"<<endl;
		    }
		  cout<<endl;
		} 

	      //========================================
	      //Estimation of a DMM on sequence j
	      //different methods
 	      Drifting_Markov * DMM;
  	      if (Poly==1)
  		{
  		  DMM = new Polynomial(seq(j), degree, false, false); 	
  		}
  	      if (SpM==1)
  		{
  		  DMM = new Splines_M(seq(j),degree,N);	
  		}
  	      if (SpH==1)
  		{
		  DMM = new Splines_H(seq(j),N);
  		} 
  	      if (Spl==1)
  		{
 		  DMM = new Splines(seq(j),N);
  		}
	      //========================================

	      if (L==1)  
		{	      
		  cout<<"L ="<<setprecision(10)<<DMM->log_likelihood(seq(j))<<endl;
		}
	      if (AIC==1) 
		{
		  cout<<"AIC ="<<setprecision(10)<<DMM->AIC(seq(j))<<endl;
		}
	      if (BIC==1) 
		{
		  cout<<"BIC ="<<setprecision(10)<<DMM->BIC(seq(j))<<endl;
		}
	      if (l==1)   
		{
		  const SequenceSet seq_l(sequence_file_l, alphabet_file, order);  
		  nbs2=seq_l.tell_nb_sequence();
		  for(k=0;k<nbs2;k++)
		    {
		      cout<<seq_l.tell_seq_name(k)<<" : ";
		      cout<<"l ="<<setprecision(10)<<DMM->log_likelihood(seq_l(k))<<endl;
		    }
		}
	      if (aic==1) 
		{
		  const SequenceSet seq_aic(sequence_file_aic, alphabet_file, order);  
		  nbs2=seq_aic.tell_nb_sequence();
		  for(k=0;k<nbs2;k++)
		    {
		      cout<<seq_aic.tell_seq_name(k)<<" : ";
		      cout<<"aic ="<<setprecision(10)<<DMM->AIC(seq_aic(k))<<endl;
		    }
		}
	      if (bic==1) 
		{
		  const SequenceSet seq_bic(sequence_file_bic, alphabet_file, order);  
		  nbs2=seq_bic.tell_nb_sequence();
		  for(k=0;k<nbs2;k++)
		    {
		      cout<<seq_bic.tell_seq_name(k)<<" : ";
		      cout<<"bic ="<<setprecision(10)<<DMM->BIC(seq_bic(k))<<endl;
		    }
		}
	      if (law==1) 
		{
		  DMM->proba_stat_evol(j);
		} 
	      if (dist==1) 
		{
		  DMM->distrib_evol(j);
		} 
	      if (slaw==1) 
		{
		  if ((0<=in)&&(in<out)&&(out<seq(j).tell_length()))
		    {
		      DMM->proba_stat_evol(j,in,out);
		    } 
		  else
		    {
		      cout<<"No stationary laws : in and/or out bad defined"<<endl;
		    }
		}
	      if (sdist==1) 
		{
		  if ((0<=in)&&(in<out)&&(out<seq(j).tell_length()))
		    {
		      DMM->distrib_evol(j,in,out);
		    } 
		  else
		    {
		      cout<<"No distributions : in and/or out bad defined"<<endl;
		    }
		}
	      //++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	      //   NOT BEAUTIFUL! NOT VERY USEFUL!
	      //++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
	      if (JNSQ==1)
		{
		  cout<<"JNSQ_DMM ="<<setprecision(10)<<DMM->JNSQ_DMM(seq(j))<<endl;
		  cout<<"JNSQ_MM  ="<<setprecision(10)<<DMM->JNSQ_MM(seq(j))<<endl;
		  cout<<"JNSQ_HMM  =";
		  cout<<setprecision(10)<<DMM->JNSQ_HMM(seq(j), model_hmm, viterbi_hmm, order_hmm, etat_hmm);
		  cout<<endl;	
		}
	      //++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++	    


	      //Configuration files and result files
	      //Polynomial method = 0
	      //Splines_M method = 1
	      //Splines_H method = 2
	      //Splines method = 3
	     if (config==1)
		{	
		  //Configuration file	  
		  ostringstream oss;
		  oss<<"config_"<<j<<".out";
		  const char * config=oss.str().c_str();

		  ofstream cf(config);
		  DMM->config_file(cf);
		  cf.close();
		  cout<<"Output file: "<<"config_"<<j<<".out"<<endl;

		  //Result file
		  ostringstream oss2;
		  oss2<<"result_"<<j<<".out";
		  const char * result=oss2.str().c_str();
		  ofstream rf(result);
		  DMM->printinfo(seq(j),rf); 
		  rf.close();
		  cout<<"Output file: "<<"result_"<<j<<".out"<<endl;
		} 
	     
	     //Transition matrix file
	     if (PI==1)
	       {
		 ostringstream pits;
		 pits<<"Pit_"<<j<<".out";
		 const char * pitrans=pits.str().c_str();

		 int compt;
		 int len=DMM->length();
		 ofstream pit(pitrans);
		 int pas= len/10000 +1; //"+1" for sequence size smaller than 10000
		 for(compt=0;compt<len;compt=compt+pas)
		   {
		     DMM->print_Pit((unsigned long)(compt), pit);
		   }
		 pit.close();
		 cout<<"Output file: "<<"Pit_"<<j<<".out"<<endl;
	       }

	      //Simulation files
	      if (simu==1)
		{ 
		  ostringstream oss3;
		  oss3<<"simulation_"<<j<<".out";
		  const char * simul=oss3.str().c_str();
		  ofstream sim(simul);
		  DMM->simulation(alphabet_file,sim);
		  sim.close(); 
		  cout<<"Output file: "<<"simulation_"<<j<<".out"<<endl;
		}

	      delete DMM;
	    }
	} 
      //=====================================
      // Mean in sequences of sequence_file
      //=====================================

      else 
	{
	  const SequenceSet seqset(sequence_mean_file, alphabet_file, order);  
	  int i,j,k;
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

	  if(VERBOSE)
	    {
	      cout<<endl;
	      cout<<"***************"<<endl;
	      cout<<"*    Data     *"<<endl;
	      cout<<"***************"<<endl<<endl;
	      cout<<"Alphabet = {"<<alpha.int_to_str(0);
	      for(i=1;i<alpha.tell_alphabet_size();i++)
		{
		  cout<<","<<alpha.int_to_str(i);
		}
	      cout<<"}"<<endl;
	      cout<<"Sequences = "<<sequence_mean_file<<endl;
	      cout<<"Sequences size = "<<seqset(0).tell_length()<<endl;
	      cout<<"Order = "<<order<<endl;
	      if ((SpM==1)||(Poly==1))
		{
		  cout<<"Degree = "<<degree<<endl;
		}
	      if ((SpH==1)||(Spl==1))
		{
		  cout<<"Degree = 3"<<endl;
		}
	      cout<<endl;
	    }

	  //========================================
	  //Estimation of a DMM on all the sequence
	  //different methods
	  Drifting_Markov * DMM;
	  if (Poly==1)
	    {
	      DMM = new Polynomial(seqset, degree, false, false); 	
	    }
	  if (SpM==1)
	    {
	      DMM = new Splines_M(seqset,degree,N);	
	    }
	  if (SpH==1)
	    {
	      DMM = new Splines_H(seqset,N);
	    } 
	  if (Spl==1)
	    {
	      DMM = new Splines(seqset,N);
	    }
	  //========================================

	  if (l==1)   
	    {
	      const SequenceSet seq_l(sequence_file_l, alphabet_file, order);  
	      nbs2=seq_l.tell_nb_sequence();
	      for(k=0;k<nbs2;k++)
		{
		  cout<<seq_l.tell_seq_name(k)<<" : ";
		  cout<<"l ="<<setprecision(10)<<DMM->log_likelihood(seq_l(k))<<endl;
		}
	    }
	  if (aic==1) 
	    {
	      const SequenceSet seq_aic(sequence_file_aic, alphabet_file, order);  
	      nbs2=seq_aic.tell_nb_sequence();
	      for(k=0;k<nbs2;k++)
		{
		  cout<<seq_aic.tell_seq_name(k)<<" : ";
		  cout<<"aic ="<<setprecision(10)<<DMM->AIC(seq_aic(k))<<endl;
		}
	    }
	  if (bic==1) 
	    {
	      const SequenceSet seq_bic(sequence_file_bic, alphabet_file, order);  
	      nbs2=seq_bic.tell_nb_sequence();
	      for(k=0;k<nbs2;k++)
		{
		  cout<<seq_bic.tell_seq_name(k)<<" : ";
		  cout<<"bic ="<<setprecision(10)<<DMM->BIC(seq_bic(k))<<endl;
		}
	    }
	  if (law==1) 
	    {
	      DMM->proba_stat_evol(0);
	    } 
	  if (slaw==1) 
	    {
	      if ((0<=in)&&(in<out)&&(out<seqset(0).tell_length()))
		{
		  DMM->proba_stat_evol(0,in,out);
		} 
	      else
		{
		  cout<<"No stationary laws : in and/or out bad defined"<<endl;
		}
	    }
	  if (dist==1) 
	    {
	      DMM->distrib_evol(0);
	    } 
	  if (sdist==1) 
	    {
	      if ((0<=in)&&(in<out)&&(out<seqset(0).tell_length()))
		{
		  DMM->distrib_evol(0,in,out);
		} 
	      else
		{
		  cout<<"No distributions : in and/or out bad defined"<<endl;
		}
	    }	  


	  //Configuration file and result file	
	  //Polynomial method = 0
	  //Splines_M method = 1
	  //Splines_H method = 2
	  //Splines method = 3
	  if (config==1)
	    {
	      ostringstream oss;
	      oss<<"config_sm.out";
	      const char * config=oss.str().c_str();
	      ofstream cf(config);
	      DMM->config_file(cf);
	      cf.close();
	      cout<<"Output file: "<<"config_sm.out"<<endl;

	      ostringstream oss2;
	      oss2<<"result_sm.out";
	      const char * result=oss2.str().c_str();
	      ofstream rf(result);
	      DMM->printinfo(alpha,rf); 
	      rf.close();
	      cout<<"Output file: "<<"result_sm.out"<<endl;
	    }  
	  
	  //Transition matrix file
	  if (PI==1)
	    {
	      ostringstream pits;
	      pits<<"Pit_sm.out";
	      const char * pitrans=pits.str().c_str();

	      int compt;
	      int len=DMM->length();
	      ofstream pit(pitrans);
	      int pas= len/10000 +1; //"+1" for sequence size smaller than 10000
	      for(compt=0;compt<len;compt=compt+pas)
		{
		  DMM->print_Pit((unsigned long)(compt), pit);
		}
	      pit.close();
	      cout<<"Output file: "<<"Pit_sm.out"<<endl;
	    }
	  
	  //Simulation file
	  if (simu==1)
	    {
	      ostringstream oss3;
	      oss3<<"simulation_sm.out";
	      const char * simul=oss3.str().c_str();
	      ofstream sim(simul);
	      DMM->simulation(alphabet_file,sim);
	      sim.close();
	      cout<<"Output file: "<<"simulation_sm.out"<<endl;
	    }
	}
    }

  /*************************************/
  /*************************************/
  /*************************************/
  /*************************************/
  /***                               ***/
  /***          Model-file           ***/
  /***                               ***/
  /*************************************/
  /*************************************/
  /*************************************/
  /*************************************/
  

  else
    {
      int i,j,k;
      j=-1;  
      int nbs2;
   
      //========================================
      //Construction of a DMM by a model file
      Drifting_Markov * DMM;
      int bad_model=0;	 
      ifstream mf(model_file);
      int method;
      mf>>method;
      mf.close();

      if (Poly==1)
	{
	  if(method!=0)
	    {
	      cerr<<"Error: You do not use Polynomial method."<<endl;
	      bad_model=1;
	    }
	  else
	    {
	      DMM = new Polynomial(model_file); 
	    }	
	}
      if (SpM==1)
	{
	  if(method!=1)
	    {
	      cerr<<"Error: You do not use Splines_M method."<<endl;
	      bad_model=1;
	    }
	  else
	    {
	      DMM = new Splines_M(model_file);	
	    }
	}
      if (SpH==1)
	{
	  if(method!=2)
	    {
	      cerr<<"Error: You do not use Splines_H method."<<endl;
	      bad_model=1;
	    }
	  else
	    {
	      DMM = new Splines_H(model_file);
	    }
	} 
      if (Spl==1)
	{
	  if(method!=3)
	    {
	      cerr<<"Error: You do not use Splines method."<<endl;
	      bad_model=1;
	    }
	  else
	    {
	      DMM = new Splines(model_file);
	    }
	}

      if(bad_model==1)
	{
	  delete DMM;
	  return 0;
	}
      //========================================
 
      order=DMM->order();

      if(VERBOSE)
	{ 
	  cout<<endl;
	  cout<<"***************"<<endl;
	  cout<<"*    Data     *"<<endl;
	  cout<<"***************"<<endl<<endl;
	  cout<<"Alphabet = {"<<alpha.int_to_str(0);
	  for(i=1;i<alpha.tell_alphabet_size();i++)
	    {
	      cout<<","<<alpha.int_to_str(i);
	    }
	  cout<<"}"<<endl;
	  cout<<"Sequence size = "<<DMM->length()<<endl;
	  cout<<"Order = "<<order<<endl;
	  if ((SpM==1)||(Poly==1))
	    {
	      cout<<"Degree = "<<DMM->degree()<<endl;
	    }
	  if ((SpH==1)||(Spl==1))
	    {
	      cout<<"Degree = 3"<<endl;
	    }
	  cout<<endl;
	}

      if (l==1)   
	{
	  const SequenceSet seq_l(sequence_file_l, alphabet_file, order);  
	  nbs2=seq_l.tell_nb_sequence();
	  for(k=0;k<nbs2;k++)
	    {
	      cout<<seq_l.tell_seq_name(k)<<" : ";
	      cout<<"l ="<<setprecision(10)<<DMM->log_likelihood(seq_l(k))<<endl;
	    }
	}
      if (aic==1) 
	{
	  const SequenceSet seq_aic(sequence_file_aic, alphabet_file, order);  
	  nbs2=seq_aic.tell_nb_sequence();
	  for(k=0;k<nbs2;k++)
	    {
	      cout<<seq_aic.tell_seq_name(k)<<" : ";
	      cout<<"aic ="<<setprecision(10)<<DMM->AIC(seq_aic(k))<<endl;
	    }
	}
      if (bic==1) 
	{
	  const SequenceSet seq_bic(sequence_file_bic, alphabet_file, order);  
	  nbs2=seq_bic.tell_nb_sequence();
	  for(k=0;k<nbs2;k++)
	    {
	      cout<<seq_bic.tell_seq_name(k)<<" : ";
	      cout<<"bic ="<<setprecision(10)<<DMM->BIC(seq_bic(k))<<endl;
	    }
	}
      if (law==1) 
	{
	  DMM->proba_stat_evol(j);
	} 
      if (slaw==1) 
	{
	  if ((0<=in)&&(in<out)&&(out<DMM->length()))
	    {
	      DMM->proba_stat_evol(j,in,out);
	    } 
	  else
	    {
	      cout<<"No stationary laws : in and/or out bad defined"<<endl;
	    }
	}
      if (dist==1) 
	{
	  DMM->distrib_evol(j);
	} 
      if (sdist==1) 
	{
	  if ((0<=in)&&(in<out)&&(out<DMM->length()))
	    {
	      DMM->distrib_evol(j,in,out);
	    } 
	  else
	    {
	      cout<<"No distributions : in and/or out bad defined"<<endl;
	    }
	}	    
      //Configuration file and result file
      if (config==1)
	{
	  ostringstream oss;
	  oss<<"config.out";
	  const char * config=oss.str().c_str();
	  ofstream cf(config);
	  DMM->config_file(cf);
	  cf.close();
	  cout<<"Output file: "<<"config.out"<<endl;

	  ostringstream oss2;
	  oss2<<"result.out";
	  const char * result=oss2.str().c_str();
	  ofstream rf(result);
	  DMM->printinfo(alpha,rf); 
	  rf.close();	
	  cout<<"Output file: "<<"result.out"<<endl;
	}  
	  	
      //Transition matrix file
      if (PI==1)
	{
	  ostringstream pits;
	  pits<<"Pit.out";
	  const char * pitrans=pits.str().c_str();

	  int compt;
	  int len=DMM->length();
	  ofstream pit(pitrans);
	  int pas= len/10000 +1; //"+1" for sequence size smaller than 10000
	  for(compt=0;compt<len;compt=compt+pas)
	    {
	      DMM->print_Pit((unsigned long)(compt), pit);
	    }
	  pit.close();
	  cout<<"Output file: "<<"Pit.out"<<endl;
	}
	  
  
      //Simulation file
      if (simu==1)
	{
	  ostringstream oss3;
	  oss3<<"simulation.out";
	  const char * simul=oss3.str().c_str();
	  ofstream sim(simul);
	  DMM->simulation(alphabet_file,sim);
	  sim.close();
	  cout<<"Output file: "<<"simulation.out"<<endl;
	}
      delete DMM;
    }
  return 0;
}        



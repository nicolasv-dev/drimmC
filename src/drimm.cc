/* drimm.cc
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

//DRIMM 2.8.4: with -sm and -ss, a sequence X_0 .. X_m is (the beginning of) a sample path of
//a chain of size n_h: the size n_h given by -n must be at least m (as in drimmR)
static void check_model_sizes(const SequenceSet & seqset, const long * n, const char * option)
{
  for(int k=0;k<seqset.tell_nb_sequence();k++)
    {
      long m=seqset(k).tell_length()-1;
      if (n[k]<m)
	{
	  cerr<<" "<<option<<": the model size of the sequence "<<seqset.tell_seq_name(k)
	      <<" is "<<n[k]<<", smaller than its length - 1 = "<<m<<"."<<endl;
	  cerr<<" -n: a sequence X_0 .. X_m is (the beginning of) a chain of size n >= m."<<endl;
	  exit(1);
	}
    }
}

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
  //File describing the alphabet (a).
  char  * alphabet_file=NULL  ;
  //Base name for all output files.
  char  * output_file=NULL  ;
  //File containing model size (s,ss,sm).
  char  * model_size_file=NULL  ; 
  //File containing sequences (s).
  char  * sequence_file=NULL  ; 
  //File containing sequences (sm).
  char  * sequence_mean_file=NULL  ;
  //File containing sequences (ss).
  char  * sequence_sum_file=NULL  ;
  //File containing sequences for the computation of the log-likelihood
  char  * sequence_file_l=NULL  ;
  //File containing sequences for the computation of AIC
  char  * sequence_file_aic=NULL  ;
  //File containing sequences for the computation of BIC
  char  * sequence_file_bic=NULL  ;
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
  int PolyM=0;
  int Smax=0;  //DRIMM 2.7: softmax model (-Softmax)
  //Splines number of segments and methods
  int N=0;
  //Splines number of aller-retour
  int Nar=0;
  //Computation of log-likelihood, AIC, BIC, stationary laws?
  int L=0;
  int AIC=0; 
  int BIC=0;
  int l=0;
  int aic=0; 
  int bic=0;
  int law=0;
  int slaw=0; 
  int dist=0;
  int sdist=0;
  int model=0;
  long in_l =-1;
  long out_l=-1;
  long in_d =-1;
  long out_d=-1;
  int model_size =0;
  // long * n =new long [100] ; // = NULL ;
  long * n = NULL ;
  long nms = 0;  //DRIMM 2.7: number of model sizes read in <model_size_file>
  long z= 0 ;

  //Order?
  int ord=0;
  //Degree?
  int deg=0;
  //model size ?
  int ns=0;  
  //Number of segments?
  int Ns=0;
  //Number of aller-retour?
  int Nars=0;
  //Pi_t?
  int PI=0;
  //Simulation?
  int simu=0;
  int nb_simu=0;
  //Simple model?
  int fs=0;
  //Mean model?
  int fsm=0;
  //Sum model?
  int fss=0;
  //Reliability measures
  int R=0,A=0,M=0,lb=0,r =0;
  int s1R=0,s1A=0,s1M=0,s1lb=0,s1r =0;
  long in_R =-1;
  long out_R=-1;
  long in_A =-1;
  long out_A=-1;
  long in_M =-1;
  long out_M=-1;
  long in_lb =-1;
  long out_lb=-1;
  long in_r =-1;
  long out_r=-1;
 //Help
  int h=0;
  int i=0;

  srand ( time(NULL) );

  // Parameters checking
  int error =0;

  while (num_arg < argc)
    {
      if (strcmp (argv[num_arg], "-SpM") == 0)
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
	      if (strcmp (argv[num_arg], "-PolyM") == 0)
		{
		  PolyM=1;
		  num_arg++ ;
		} 
	      else 
	      if (strcmp (argv[num_arg], "-Softmax") == 0)
		{
		  Smax=1;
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
		      exit(1);
		    }
		    testfile.close();
		    unlink(output_file);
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
		    if (strcmp (argv[num_arg], "-s") == 0)
		      {
			num_arg++ ;
			fs=1;
			sequence_file= argv[num_arg] ;
			ifstream testfile(sequence_file);
			if (!testfile.good()) {
			  cerr <<  "Unable to open file " << sequence_file << endl;
			  exit(1);
			}
			testfile.close();
			num_arg++ ;
		      } 
		    else 
		      if (strcmp (argv[num_arg], "-sm") == 0)
			{
			  num_arg++ ;
			  fsm=1;
			  sequence_mean_file= argv[num_arg] ;
			  ifstream testfile(sequence_mean_file);
			  if (!testfile.good()) {
			    cerr <<  "Unable to open file " << sequence_mean_file << endl;
			    exit(1);
			  }
			  testfile.close();
			  num_arg++ ;
			} 
		      else 
			if (strcmp (argv[num_arg], "-ss") == 0)
			  {
			    num_arg++ ;
			    fss=1;
			    sequence_sum_file= argv[num_arg] ;
			    ifstream testfile(sequence_sum_file);
			    if (!testfile.good()) {
			      cerr <<  "Unable to open file " << sequence_sum_file << endl;
			      exit(1);
			    }
			    testfile.close();
			    num_arg++ ;
			  } 
			else 
			  if (strcmp (argv[num_arg], "-n") == 0)
			    {
			      num_arg++ ;
			      ns=1;
			      if(is_number(argv[num_arg]))
				{
				  if(num_arg  < argc && is_number(argv[num_arg]) )
				    {
				      model_size= atoi(argv[num_arg]); 
				      num_arg++ ;
				    }
				  else
				    {
				      cerr <<  "Unable to read -n <model_size> " << endl;
				      exit(1);		
				    }
				}
			      else
				{
				  model_size_file= argv[num_arg] ;
				  ifstream testfile(model_size_file);
				  if (!testfile.good()) {
				    cerr <<  "Unable to open file " << model_size_file << endl;
				    exit(1);
				  }
				  testfile.close();
				  num_arg++;				  
				}
			    } 			 
			  else 
			    if (strcmp (argv[num_arg], "-order") == 0)
			      {
				num_arg++ ;
				ord=1;
				if(num_arg  < argc && is_number(argv[num_arg]) )
				  {
				    order= atoi(argv[num_arg]); 
				    num_arg++ ;
				  }
				else
				  {
				    cerr <<  "Unable to read -order <order> " << endl;
				    exit(1);		
				  }
			      } 
			    else 
			      if (strcmp (argv[num_arg], "-deg") == 0)
				{
				  num_arg++ ;
				  deg=1;
				  if(num_arg  < argc && is_number(argv[num_arg]) )
				    {
				      degree = atoi(argv[num_arg]);  
				      num_arg++ ;
				    }
				  else
				    {
				      cerr <<  "Unable to read -deg <degree> " << endl;
				      exit(1);		
				    }
				}  
			      else 
				if (strcmp (argv[num_arg], "-N") == 0)
				  {
				    num_arg++ ;
				    Ns=1;
				    if(num_arg  < argc && is_number(argv[num_arg]) )
				      {
					N= atoi(argv[num_arg]); 
					num_arg++ ;
				      }
				    else
				      {
					cerr <<  "Unable to read -N <Number of segments>0> " << endl;
					exit(1);		
				      }
				  } 
				else 
				  if (strcmp (argv[num_arg], "-Nar") == 0)
				    {
				      num_arg++ ;
				      Nars=1;
				      if(num_arg  < argc && is_number(argv[num_arg]) )
					{
					  Nar= atoi(argv[num_arg]); 
					  num_arg++ ;
					}
				      else
					{
					  cerr <<  "Unable to read -Nar <Number of ar>0> " << endl;
					  exit(1);		
					}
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
					      ifstream testfile(sequence_file_l);
					      if (!testfile.good()) {
						cerr <<  "Unable to open file " << sequence_file_l << endl;
						exit(1);
					      }
					      testfile.close();
					      num_arg++ ;
					    } 
					  else 
					    if (strcmp (argv[num_arg], "-aic") == 0)
					      {
						aic=1;
						num_arg++ ;
						sequence_file_aic= argv[num_arg] ;
						ifstream testfile(sequence_file_aic);
						if (!testfile.good()) {
						  cerr <<  "Unable to open file " << sequence_file_aic << endl;
						  exit(1);
						}
						testfile.close();
						num_arg++ ;
					      } 
					    else 
					      if (strcmp (argv[num_arg], "-bic") == 0)
						{
						  bic=1;
						  num_arg++ ;
						  sequence_file_bic= argv[num_arg] ;
						  ifstream testfile(sequence_file_bic);
						  if (!testfile.good()) {
						    cerr <<  "Unable to open file " << sequence_file_bic << endl;
						    exit(1);
						  }
						  testfile.close();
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
						      if(num_arg  < argc && is_number(argv[num_arg]) )
							{
							  in_l = atoi(argv[num_arg]);
							  num_arg++ ;
							}
						      else
							{
							  cerr <<  "Unable to read -slaw <in_l>0> " << endl;
							  exit(1);		
							}
						      if(num_arg  < argc && is_number(argv[num_arg]) )
							{
							  out_l = atoi(argv[num_arg]);
							  num_arg++;
							}
						      else
							{
							  cerr <<  "Unable to read -slaw <out_l>0> " << endl;
							  exit(1);		
							}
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
							  if(num_arg  < argc && is_number(argv[num_arg]) )
							    {
							      in_d = atoi(argv[num_arg]);
							      num_arg++ ;
							    }
							  else
							    {
							      cerr <<  "Unable to read -sdist <in_d>0> " << endl;
							      exit(1);		
							    }
							  if(num_arg  < argc && is_number(argv[num_arg]) )
							    {
							      out_d = atoi(argv[num_arg]);
							      num_arg++;
							    }
							  else
							    {
							      cerr <<  "Unable to read -sdist <out_d>0> " << endl;
							      exit(1);		
							    }
							} 
						      else 
							if (strcmp (argv[num_arg], "-nv") == 0)
							  {
							    VERBOSE=0;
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

								num_arg++ ;
								simu=1;
								if(num_arg  < argc && is_number(argv[num_arg]) )
								  {
								    nb_simu= atoi(argv[num_arg]); 
								    num_arg++ ;
								  }
								else
								  {
								    cerr <<  "Unable to read -simu <nb_simu>0> " << endl;
								    exit(1);		
								  }
							      }  
							    else 
							      if (strcmp (argv[num_arg], "-R") == 0)
								{

								  num_arg++ ;
								  R=1;
								  if(num_arg  < argc && is_number(argv[num_arg]) )
								    {
								      s1R= atoi(argv[num_arg]); 
								      num_arg++ ;
								    }
								  else
								    {
								      cerr <<  "Unable to read -R <s1R>0> " << endl;
								      exit(1);		
								    }
								  if(num_arg  < argc && is_number(argv[num_arg]) )
								    {
								      in_R = atoi(argv[num_arg]);
								      num_arg++ ;
								    }
								  else
								    {
								      cerr <<  "Unable to read -R <in_R>=0> " << endl;
								      exit(1);		
								    }
								  if(num_arg  < argc && is_number(argv[num_arg]) )
								    {
								      out_R = atoi(argv[num_arg]);
								      num_arg++;
								    }
								  else
								    {
								      cerr <<  "Unable to read -R <out_R>=0> " << endl;
								      exit(1);		
								    }
								}  
							      else 
								if (strcmp (argv[num_arg], "-A") == 0)
								  {

								    num_arg++ ;
								    A=1;
								    if(num_arg  < argc && is_number(argv[num_arg]) )
								      {
									s1A= atoi(argv[num_arg]); 
									num_arg++ ;
								      }
								    else
								      {
									cerr <<  "Unable to read -A <s1A>0> " << endl;
									exit(1);		
								      }
								    if(num_arg  < argc && is_number(argv[num_arg]) )
								      {
									in_A = atoi(argv[num_arg]);
									num_arg++ ;
								      }
								    else
								      {
									cerr <<  "Unable to read -A <in_A>=0> " << endl;
									exit(1);		
								      }
								    if(num_arg  < argc && is_number(argv[num_arg]) )
								      {
									out_A = atoi(argv[num_arg]);
									num_arg++;
								      }
								    else
								      {
									cerr <<  "Unable to read -A <out_A>=0> " << endl;
									exit(1);		
								      }
								  }  
								else 
								  if (strcmp (argv[num_arg], "-M") == 0)
								    {

								      num_arg++ ;
								      M=1;
								      if(num_arg  < argc && is_number(argv[num_arg]) )
									{
									  s1M= atoi(argv[num_arg]); 
									  num_arg++ ;
									}
								      else
									{
									  cerr <<  "Unable to read -M <s1M>0> " << endl;
									  exit(1);		
									}
								      if(num_arg  < argc && is_number(argv[num_arg]) )
									{
									  in_M = atoi(argv[num_arg]);
									  num_arg++ ;
									}
								      else
									{
									  cerr <<  "Unable to read -M <in_M>=0> " << endl;
									  exit(1);		
									}
								      if(num_arg  < argc && is_number(argv[num_arg]) )
									{
									  out_M = atoi(argv[num_arg]);
									  num_arg++;
									}
								      else
									{
									  cerr <<  "Unable to read -M <out_M>=0> " << endl;
									  exit(1);		
									}
								    }  
								  else 
								    if (strcmp (argv[num_arg], "-lb") == 0)
								      {

									num_arg++ ;
									lb=1;
									if(num_arg  < argc && is_number(argv[num_arg]) )
									  {
									    s1lb= atoi(argv[num_arg]); 
									    num_arg++ ;
									  }
									else
									  {
									    cerr <<  "Unable to read -lb <s1lb>0> " << endl;
									    exit(1);		
									  }
									if(num_arg  < argc && is_number(argv[num_arg]) )
									  {
									    in_lb = atoi(argv[num_arg]);
									    num_arg++ ;
									  }
									else
									  {
									    cerr <<  "Unable to read -lb <in_lb>=0> " << endl;
									    exit(1);		
									  }
									if(num_arg  < argc && is_number(argv[num_arg]) )
									  {
									    out_lb = atoi(argv[num_arg]);
									    num_arg++;
									  }
									else
									  {
									    cerr <<  "Unable to read -lb <out_lb>=0> " << endl;
									    exit(1);		
									  }
								      }  
								    else 
								      if (strcmp (argv[num_arg], "-r") == 0)
									{

									  num_arg++ ;
									  r=1;
									  if(num_arg  < argc && is_number(argv[num_arg]) )
									    {
									      s1r= atoi(argv[num_arg]); 
									      num_arg++ ;
									    }
									  else
									    {
									      cerr <<  "Unable to read -r <s1r>0> " << endl;
									      exit(1);		
									    }
									  if(num_arg  < argc && is_number(argv[num_arg]) )
									    {
									      in_r = atoi(argv[num_arg]);
									      num_arg++ ;
									    }
									  else
									    {
									      cerr <<  "Unable to read -r <in_r>=0> " << endl;
									      exit(1);		
									    }
									  if(num_arg  < argc && is_number(argv[num_arg]) )
									    {
									      out_r = atoi(argv[num_arg]);
									      num_arg++;
									    }
									  else
									    {
									      cerr <<  "Unable to read -r <out_r>=0> " << endl;
									      exit(1);		
									    }
									}  
								      else 
									if (strcmp (argv[num_arg], "-cf") == 0)
									  {
									    model=1;
									    num_arg++ ;
									    model_file= argv[num_arg] ;
									    ifstream testfile(model_file);
									    if (!testfile.good()) {
									      cerr <<  "Unable to open file " << model_file << endl;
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
									      cerr<<"DRIMM v" PACKAGE_VERSION<<endl<<endl;
									      cerr<< "WAY TO DO : "<< argv[0]<<endl
										  << "   {"<<endl
										  << "    -SpM -N <Number of segments>0> OR"<<endl
										  << "    -SpH -N <Number of segments>0> -Nar <Number of ar>0> OR"<<endl
										  << "    -Spl -N <Number of segments>0> -Nar <Number of ar>0> OR"<<endl
										  << "    -Poly OR"<<endl
										  << "    -PolyM OR"<<endl
										  << "    -Softmax"<<endl
										  << "   }"<<endl
										  << "   {"<<endl
										  << "    -s <sequence_file> OR"<<endl
										  << "    -sm <sequence_mean_file> OR"<<endl
										  << "    -ss <sequence_sum_file>"<<endl
										  << "   }"<<endl
										  << "   {"<<endl
										  << "    -deg <degree>=0>"<<endl
										  << "   }"<<endl
										  << "   -order <order>=0>"<<endl
										  << "   -out <basename>"<<endl
										  << "   -a <alphabet_file>"<<endl
										  << "   [-n <model_size_file>] OR"<<endl
										  << "   [-n <model_size>0>]"<<endl
										  << "   [-L]"
										  << " [-AIC]"
										  << " [-BIC]"<<endl
										  << "   [-l <sequence_file_l>]"
										  << " [-aic <sequence_file_aic>]"
										  << " [-bic <sequence_file_bic>]"<<endl
										  << "   [-law]"
										  << " [-slaw <in_l>=0> <out_l>=0>]"<<endl
										  << "   [-dist]"
										  << " [-sdist <in_d>=0> <out_d>=0>]"<<endl
										  << "   [-pi]"
										  << " [-simu <nb_simu>0>]"
										  << " [-R <s1R>0> <in_R>=0> <out_R>=0>]"
										  << " [-A <s1A>0> <in_A>=0> <out_A>=0>]"
										  << " [-M <s1M>0> <in_M>=0> <out_M>=0>]"
										  << " [-lb <s1lb>0> <in_lb>=0> <out_lb>=0>]"
										  << " [-r <s1r>0> <in_r>=0> <out_r>=0>]"
										  << " [-nv]"
										  << " [-h]"<<endl
										  << endl 
										  << "OR : "<< argv[0]<<endl
										  << "   -cf <model_file>"
										  << " -a <alphabet_file>"
										  << " -out <basename>"<<endl
										  << "   [-l <sequence_file_l>]"
										  << " [-aic <sequence_file_aic>]"
										  << " [-bic <sequence_file_bic>]"<<endl
										  << "   [-law]"
										  << " [-slaw <in_l>0> <out_l>0>]"<<endl
										  << "   [-dist]"
										  << " [-sdist <in_d>0> <out_d>0>]"<<endl
										  << "   [-pi]"
										  << " [-simu <nb_simu>0>]"
										  << " [-R <s1R>0> <in_R>=0> <out_R>=0>]"
										  << " [-A <s1A>0> <in_A>=0> <out_A>=0>]"
										  << " [-M <s1M>0> <in_M>=0> <out_M>=0>]"
										  << " [-lb <s1lb>0> <in_lb>=0> <out_lb>=0>]"
										  << " [-r <s1r>0> <in_r>=0> <out_r>=0>]"
										  << " [-nv]"
										  << " [-h]"<<endl							  
										  <<endl;
									      return (1) ;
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

      cout<<"DRIMM v" PACKAGE_VERSION<<endl<<endl;

      cout<<"Use 0: DRIMM -h"
	  <<endl<<endl;

      cout<<"Use 1: DRIMM"
	  << "   {"<<endl
	  << "    -SpM -N <Number of segments>0> OR"<<endl
	  << "    -SpH -N <Number of segments>0> -Nar <Number of ar>0> OR"<<endl
	  << "    -Spl -N <Number of segments>0> -Nar <Number of ar>0> OR"<<endl
	  << "    -Poly OR"<<endl
	  << "    -PolyM OR"<<endl
	  << "    -Softmax"<<endl
	  << "   }"<<endl
	  << "   {"<<endl
	  << "    -s <sequence_file> OR"<<endl
	  << "    -sm <sequence_mean_file> OR"<<endl
	  << "    -ss <sequence_sum_file>"<<endl
	  << "   }"<<endl
	  << "   {"<<endl
	  << "    -deg <degree>=0>"<<endl
	  << "   }"<<endl
	  << "   -order <order>=0>"<<endl
	  << "   -out <basename>"<<endl
	  << "   -a <alphabet_file>"<<endl
	  << "   [-n <model_size_file>] OR"<<endl
	  << "   [-n <model_size>]"<<endl
	  << "   [-L]"
	  << " [-AIC]"
	  << " [-BIC]"<<endl
	  << "   [-l <sequence_file_l>]"
	  << " [-aic <sequence_file_aic>]"
	  << " [-bic <sequence_file_bic>]"<<endl
	  << "   [-law]"
	  << " [-slaw <in_l>=0> <out_l>=0>]"<<endl
	  << "   [-dist]"
	  << " [-sdist <in_d>=0> <out_d>=0>]"<<endl
	  << "   [-pi]"
	  << " [-simu <nb_simu>0>]"
	  << " [-R <s1R>0> <in_R>=0> <out_R>=0>]"
	  << " [-A <s1A>0> <in_A>=0> <out_A>=0>]"
	  << " [-M <s1M>0> <in_M>=0> <out_M>=0>]"
	  << " [-lb <s1lb>0> <in_lb>=0> <out_lb>=0>]"
	  << " [-r <s1r>0> <in_r>=0> <out_r>=0>]"
	  << " [-nv]"
	  << " [-h]"
	  <<endl<<endl;
      
      cout<<"Use 2: DRIMM"
	  << "   -cf <model_file>"
	  << " -a <alphabet_file>"
	  << " -out <basename>"<<endl
	  << "   [-l <sequence_file_l>]"
	  << " [-aic <sequence_file_aic>]"
	  << " [-bic <sequence_file_bic>]"<<endl
	  << "   [-law]"
	  << " [-slaw <in_l>=0> <out_l>=0>]"<<endl
	  << "   [-dist]"
	  << " [-sdist <in_d>=0> <out_d>=0>]"<<endl
	  << "   [-pi]"
	  << " [-simu <nb_simu>0>]"
	  << " [-R <s1R>0> <in_R>=0> <out_R>=0>]"
	  << " [-A <s1A>0> <in_A>=0> <out_A>=0>]"
	  << " [-M <s1M>0> <in_M>=0> <out_M>=0>]"
	  << " [-lb <s1lb>0> <in_lb>=0> <out_lb>=0>]"
	  << " [-r <s1r>0> <in_r>=0> <out_r>=0>]"
	  << " [-nv]"
	  << " [-h]"
	  <<endl<<endl;


      cout<<"=============================================================================="<<endl;
      cout<<"                        DRIMM (Drifting Markov Models)                        "<<endl;
      cout<<"=============================================================================="<<endl;
      cout<<endl;
      cout<<"This program is dedicaced to the estimation and the use of";
      cout<<" Drifting Markov Models (DMM)"<<endl; 
      cout<<endl<<endl;
      
      cout<<"There is two ways to use the program :"<<endl;
      cout<<"Use 1: DMM is estimated on a sequence"<<endl;
      cout<<"Use 2: DMM is given in a model file"<<endl<<endl;

      cout<< " -SpM                                         Estimation by splines M."<<endl;
      cout<< "                                              -N must be used."<<endl;
      cout<< "                                              -n can not be used."<<endl;
      cout<< " -SpH                                         Estimation by splines H."<<endl;
      cout<< "                                              -N and -Nar must be used."<<endl;
      cout<< "                                              -n can not be used."<<endl;
      cout<< " -Spl                                         Estimation by splines."<<endl;
      cout<< "                                              -N and -Nar must be used."<<endl;
      cout<< "                                              -n can not be used."<<endl;
      cout<< " -Poly                                        Estimation by polynom (stochastic matrices)."<<endl;
      cout<< " -PolyM                                       Estimation by polynom (no stochastic matrices)."<<endl;
      cout<< " -Softmax                                     (DRIMM 2.7) Softmax DMM: Pi_t(u,v) = exp(eta_uv(t/n)) / sum_w exp(eta_uw(t/n))"<<endl;
      cout<< "                                              with eta_uv a polynom of degree -deg (Legendre basis)."<<endl;
      cout<< "                                              Maximum likelihood by Newton-Raphson (stochastic matrices)."<<endl;
      cout<< " -out <basename>                              Basename for all output files"<<endl;
      cout<< "                                              Output 'basename.config_<num>.out' with -s."<<endl;
      cout<< "                                              Output 'basename.config_sm.out' with -sm."<<endl;
      cout<< "                                              Output 'basename.config_ss.out' with -ss."<<endl;
      cout<< "                                              Output 'basename.config.out' with -cf."<<endl;
      cout<< "                                              <num> is an integer designing the number of the sequence."<<endl;
      cout<< "                                              These configuration files could be use as <model_file>." <<endl;
      cout<< " -a <alphabet_file>                           A file describing the alphabet to use." <<endl;
      cout<< " -s <sequence_file>                           A file containing sequences."<<endl;
      cout<< "                                              A DMM is estimated on each sequence (Use 1)."<<endl;
      cout<< " -sm <sequence_mean_file>                     A file containing sequences (Use 1)."<<endl;
      cout<< "                                              The DMM is the mean of the DMMs estimated on each sequence."<<endl;
      cout<< "                                              A sequence X_0 .. X_m of m+1 letters is (the beginning of) a sample"<<endl;
      cout<< "                                              path of a chain of size n_h >= m; its transitions are at the positions"<<endl;
      cout<< "                                              t/n_h, t = k .. m. The model size is n = max n_h. By default n_h = m"<<endl;
      cout<< "                                              (relative positions: each sequence is a complete chain, of its own"<<endl;
      cout<< "                                              size), as fit_dmm(fit.method = \"mean\") in drimmR. With -n <model_size>,"<<endl;
      cout<< "                                              n_h = n for all the sequences (absolute positions t/n: beginnings of"<<endl;
      cout<< "                                              chains of the same size n). With -n <model_size_file>, n_h is the size"<<endl;
      cout<< "                                              given for the sequence h."<<endl;
      cout<< "                                              -L, -AIC and -BIC use the same size n_h for each sequence: positions t/n_h"<<endl;
      cout<< "                                              (DRIMM 2.8.4; 2.8.3 used t/n), and the initial law of the model (the"<<endl;
      cout<< "                                              stationary law of Pi_{(k-1)/n}) for X_0 .. X_{k-1}. -l, -aic and -bic"<<endl;
      cout<< "                                              use n_h = m without -n and n_h = n with -n <model_size>; they can not be"<<endl;
      cout<< "                                              used with -n <model_size_file>."<<endl;
      cout<< "                                              At least one of -s or -sm or -ss must be used."<<endl;
      cout<< " -ss <sequence_sum_file>                      A file containing sequences (Use 1)."<<endl;
      cout<< "                                              One DMM is estimated on all the sequences at once (sums over the"<<endl;
      cout<< "                                              sequences). A sequence X_0 .. X_m is (the beginning of) a sample path of"<<endl;
      cout<< "                                              a chain of size n_h >= m; its transitions are at the positions t/n_h,"<<endl;
      cout<< "                                              t = k .. m. The model size is n = max n_h. By default n_h = n for all the"<<endl;
      cout<< "                                              sequences, with n = (length of the longest sequence) - 1 (absolute"<<endl;
      cout<< "                                              positions t/n: the sequences are beginnings of chains of the same size n,"<<endl;
      cout<< "                                              the shorter ones are truncated), as fit_dmm(fit.method = \"sum\") in"<<endl;
      cout<< "                                              drimmR (DRIMM 2.8.4; 2.8.3 normalized each sequence by its own size"<<endl;
      cout<< "                                              m for the estimation). With -n <model_size>, n_h = n for all the"<<endl;
      cout<< "                                              sequences. With -n <model_size_file>, n_h is the size given for the"<<endl;
      cout<< "                                              sequence h (with n_h = m for each sequence: relative positions t/m, as"<<endl;
      cout<< "                                              fit_dmm(fit.method = \"sum\", positions = \"relative\") in drimmR)."<<endl;
      cout<< "                                              -L, -AIC and -BIC use the same size n_h for each sequence. -l, -aic and"<<endl;
      cout<< "                                              -bic use the model size n; they can not be used with"<<endl;
      cout<< "                                              -n <model_size_file>."<<endl;
      cout<< "                                              At least one of -s or -sm or -ss must be used."<<endl;
      cout<< " -n <model_size>0> OR <model_size_file>       A model size OR a file containing a model size for each sequence."<<endl;
      cout<< "                                              The model size is n for a sequence X_0 .. X_n of n+1 letters"<<endl;
      cout<< "                                              (default: length of the sequence - 1 with -s and -sm, length of the"<<endl;
      cout<< "                                              longest sequence - 1 with -ss). Must be used with -s, -sm or -ss."<<endl;
      cout<< "                                              With -s, <model_size_file> contains one model size by sequence."<<endl;
      cout<< "                                              With -sm or -ss, <model_size_file> contains nbs model sizes, with nbs"<<endl;
      cout<< "                                              the number of sequences of the file (see -sm and -ss); a model size must"<<endl;
      cout<< "                                              be at least the length of its sequence - 1."<<endl;
      cout<< "                                              With -SpM, -SpH or -Spl, this option -n can not be used."<<endl;
      cout<< " -order <order>=0>                            Order of the DMM (Use 1)."<<endl;
      cout<< "                                              Order must be > 0 with -SpM or -SpH."<<endl;
      cout<< " -deg <degree>=0>                             Degree of the DMM (Use 1)."<<endl;
      cout<< "                                              Degree is useless with -SpH and -Spl. Degree is 3."<<endl;
      cout<< " -N <Number of segments>0>                    Number of segments in the case of estimation by splines."<<endl; 
      cout<< " -Nar <Number of ar>0>                        Number of allers et retours with -Spl and -SpH."<<endl;     
      cout<< "                                              (DRIMM 2.7) Two-sided allers et retours:"<<endl;
      cout<< "                                              the value and the derivative at each knot are re-estimated"<<endl;
      cout<< "                                              with the data of the two adjacent segments (block Gauss-Seidel)."<<endl;
      cout<< "                                              Converges to the least squares estimator of the C1 cubic splines."<<endl;
      cout<< "                                              (the one-sided allers et retours of DRIMM <= 2.5 diverge)."<<endl;
      cout<< " -cf <model_file>                             DMM is given by the <model_file> (Use 2)."<<endl;
      cout<< "                                              Must be used with -Poly, -PolyM, -Softmax, -Spl, -SpM, or -SpH."<<endl;
      cout<< " -L                                           Compute the log-likelihood on the estimated sequences (Use 1); see -sm, -ss."<<endl;
      cout<< " -AIC                                         Compute the AIC on the estimated sequences (Use 1); see -sm, -ss."<<endl;
      cout<< " -BIC                                         Compute the BIC on the estimated sequences (Use 1); see -sm, -ss."<<endl;
      cout<< " -l <sequence_file_l>                         Compute the log-likelihood on <sequence_file_l>."<<endl;
      cout<< " -aic <sequence_file_aic>                     Compute the aic on <sequence_file_aic>."<<endl;
      cout<< " -bic <sequence_file_bic>                     Compute the bic on <sequence_file_bic>."<<endl;
      cout<< " -law                                         Compute the stationary law of the DMM."<<endl;
      cout<< "                                              basename.trace_stat_<num>.out is an output containing the stationary law."<<endl;
      cout<< "                                              <num> is an integer designing the number of the sequence."<<endl;
      cout<< " -slaw <in_l>=0> <out_l>=0>                   Compute the stationary law of the DMM between <in_l> and <out_l>."<<endl;
      cout<< "                                              basename.trace_stat_<num>_<in_l>_<out_l>.out is an output containing the stationary law."<<endl;
      cout<< "                                              <num> is an integer designing the number of the sequence."<<endl;
      cout<< " -dist                                        Compute distributions of the DMM."<<endl;
      cout<< "                                              basename.trace_dist_<num>.out is an output containing the distributions."<<endl;
      cout<< "                                              <num> is an integer designing the number of the sequence."<<endl;
      cout<< " -sdist <in_d>=0> <out_d>=0>                  Compute the distribution of the DMM between <in_d> and <out_d>."<<endl;
      cout<< "                                              basename.trace_dist_<num>_<in_l>_<out_l>.out is an output containing the distributions."<<endl;
      cout<< "                                              <num> is an integer designing the number of the sequence."<<endl;
      cout<< " -nv                                          Mode 'not verbose'."<<endl;
      cout<< " -pi                                          Return files 'basename.Pit_<num>.out' or 'basename.Pit_sm.out'"<<endl;
      cout<< "                                              or 'basename.Pit.out' or 'basename.Pit_ss.out'"<<endl; 
      cout<< "                                              containing the matrix Pi_t for all t."<<endl;
      cout<< "                                              <num> is an integer designing the number of the sequence."<<endl; 
      cout<< " -simu  <nb_simu>0>                           Return files 'basename.simulation_<num>.out' or 'basename.simulation_sm.out'"<<endl;
      cout<< "                                              or 'basename.simulation_ss.out' or 'basename.simulation.out'"<<endl; 
      cout<< "                                              containing nb_simu sequences simulated by the DMM "<<endl;
      cout<< "                                              <num> is an integer designing the number of the sequence."<<endl; 
      cout<< " -R <s1R>0> <in_R>=0> <out_R>=0>              Compute the reliability between <in_R> and <out_R>"<<endl;
      cout<< "                                              basename.trace_R_<num>_<in_R>_<out_R>.out is an output containing the reliability."<<endl;
      cout<< "                                              <num> is an integer designing the number of the sequence."<<endl;
      cout<< " -A <s1M>0> <in_A>=0> <out_A>=0>              Compute the pointwise availability between <in_A> and <out_A>"<<endl;
      cout<< "                                              basename.trace_A_<num>_<in_A>_<out_A>.out is an output containing the availability."<<endl;
      cout<< "                                              <num> is an integer designing the number of the sequence."<<endl;
      cout<< " -M <s1M>0> <in_M>=0> <out_M>=0>              Compute the maintainability between <in_M> and <out_M>"<<endl;
      cout<< "                                              basename.trace_M_<num>_<in_M>_<out_M>.out is an output containing the maintainability."<<endl;
      cout<< "                                              <num> is an integer designing the number of the sequence."<<endl;
      cout<< " -lb <s1lb>0> <in_lb>=0> <out_lb>=0>          Compute the BMP-failure rate between <in_lb> and <out_lb>"<<endl;
      cout<< "                                              basename.trace_lb_<num>_<in_lb>_<out_lb>.out is an output containing the BMP-failure rate."<<endl;
      cout<< "                                              <num> is an integer designing the number of the sequence."<<endl;
      cout<< " -r <s1r>0> <in_r>=0> <out_r>=0>              Compute the RG-failure rate between <in_r> and <out_r>"<<endl;
      cout<< "                                              basename.trace_r_<num>_<in_r>_<out_r>.out is an output containing the RG-failure rate."<<endl;
      cout<< "                                              <num> is an integer designing the number of the sequence."<<endl;
      cout<< "                                              s1R, s1M, s1A, s1lb and s1r have to be lesser than alphabet size"<<endl;
      cout<< " -h                                           Print this help." <<endl;
      cout<<endl<<endl;
      return (h==1) ? 0 : 1; // -h: success; no argument: usage error (DRIMM 2.8)
    }

  
  //Use 2 (Configuration file)
  if (model==1)
    {
      if (model_file==NULL)
	{
	  cerr<<" Argument is missing : -cf <model_file> ?"<<endl;
	  error=1;
	}
      if (output_file==NULL)
	{
	  cerr<<" Argument is missing : -out <basename> ?"<<endl;
	  error=1;
	}
      if (alphabet_file==NULL)
	{
	  cerr<<" Argument is missing : -a <alphabet_file> ?"<<endl;
	  error=1;
	}
      // if((SpM==0)&&(SpH==0)&&(Spl==0)&&(Poly==0)&&(PolyM==0)&&(Smax==0))
      //  	{
      //  	  cerr<<" Argument is missing : -SpM? -SpH? -Spl? -Poly? -PolyM? -Softmax?"<<endl;
      //  	  error=1;
      // 	}
      // if (SpM+SpH+Spl+Poly+PolyM+Smax>1)
      // 	{
      // 	  cerr<<" You have to use ONE and only ONE of these: -SpM or -SpH or -Spl or -Poly or -PolyM or -Softmax."<<endl;
      // 	  error=1;
      // 	}
      if (SpM+SpH+Spl+Poly+PolyM+Smax>0)
       	{
       	  cerr<<" You do not have to use one of these : -SpM or -SpH or -Spl or -Poly or -PolyM or -Softmax."<<endl;
       	  cerr<<" Already defined in configuration file."<<endl;
       	 error=1;
       	}
      if(ns==1)
	{ 
	  cerr<<" You use a model. Do not use -n. That is given in model file."<<endl;
	  error=1;
	}
      if(Ns==1)
	{ 
	  cerr<<" You use a model. Do not use -N. That is given in model file."<<endl;
	  error=1;
	}
      if(ord==1)
	{ 
	  cerr<<" You use a model. Do not use -order. That is given in model file."<<endl;
	  error=1;
	}
      if(deg==1)
	{ 
	  cerr<<" You use a model. Do not use -deg. That is given in model file."<<endl;
	  error=1;
	}
     if ((slaw==1)&&((in_l<0)||(out_l<0)))
	{
	  cerr<<" Argument is bad defined : -slaw <in_l>=0> <out_l>=0> ?"<<endl;
	  error=1;
	}
     if ((slaw==1)&&(in_l>0)&&(out_l>0)&&(in_l>out_l))
	{
	  cerr<<" Argument is bad defined : -slaw <in_l>=0> <out_l>=0> with in_l <= out_l ?"<<endl;
	  error=1;
	}
      if ((sdist==1)&&((in_d==-1)||(out_d==-1)))
	{
	  cerr<<" Argument is bad defined : -sdist <in_d>=0> <out_d>=0> ?"<<endl;
	  error=1;
	}
     if ((sdist==1)&&(in_d>0)&&(out_d>0)&&(in_d>out_d))
	{
	  cerr<<" Argument is bad defined : -sdist <in_d>=0> <out_d>=0> with in_d <= out_d ?"<<endl;
	  error=1;
	}
     if ((R==1)&&((in_R==-1)||(out_R==-1)||(s1R==0)))
	{
	  cerr<<" Argument is bad defined : -R <s1R>0> <in_R>=0> <out_R>=0> ?"<<endl;
	  error=1;
	}
     if ((R==1)&&(in_R>0)&&(out_R>0)&&(in_R>out_R))
	{
	  cerr<<" Argument is bad defined : -R <in_d>=0> <out_R>=0> with in_R <= out_R ?"<<endl;
	  error=1;
	}
     if ((A==1)&&((in_A==-1)||(out_A==-1)||(s1A==0)))
	{
	  cerr<<" Argument is bad defined : -A <s1A>0> <in_A>=0> <out_A>=0> ?"<<endl;
	  error=1;
	}
      if ((A==1)&&(in_A>0)&&(out_A>0)&&(in_A>out_A))
	{
	  cerr<<" Argument is bad defined : -A <in_d>=0> <out_A>=0> with in_A <= out_A ?"<<endl;
	  error=1;
	}
      if ((M==1)&&((in_M==-1)||(out_M==-1)||(s1M==0)))
	{
	  cerr<<" Argument is bad defined : -M <s1M>0> <in_M>=0> <out_M>=0> ?"<<endl;
	  error=1;
	}
      if ((M==1)&&(in_M>0)&&(out_M>0)&&(in_M>out_M))
	{
	  cerr<<" Argument is bad defined : -M <in_d>=0> <out_M>=0> with in_M <= out_M ?"<<endl;
	  error=1;
	}
      if ((lb==1)&&((in_lb==-1)||(out_lb==-1)||(s1lb==0)))
	{
	  cerr<<" Argument is bad defined : -lb <s1lb>0> <in_lb>=0> <out_lb>=0> ?"<<endl;
	  error=1;
	}
      if ((lb==1)&&(in_lb>0)&&(out_lb>0)&&(in_lb>out_lb))
	{
	  cerr<<" Argument is bad defined : -lb <in_d>=0> <out_lb>=0> with in_lb <= out_lb ?"<<endl;
	  error=1;
	}
      if ((r==1)&&((in_r==-1)||(out_r==-1)||(s1r==0)))
	{
	  cerr<<" Argument is bad defined : -r <s1r>0> <in_r>=0> <out_r>=0> ?"<<endl;
	  error=1;
	}
      if ((r==1)&&(in_r>0)&&(out_r>0)&&(in_r>out_r))
	{
	  cerr<<" Argument is bad defined : -r <in_d>=0> <out_r>=0> with in_r <= out_r ?"<<endl;
	  error=1;
	}
      if((sequence_file_l==NULL)&&(l==1))
	{
	  cerr<<" Argument is missing : -l <sequence_file_l> ?"<<endl;
	  error=1;
	}
      if((sequence_file_aic==NULL)&&(aic==1))
	{
	  cerr<<" Argument is missing : -aic <sequence_file_aic> ?"<<endl;
	  error=1;
	}
      if((sequence_file_bic==NULL)&&(bic==1))
	{
	  cerr<<" Argument is missing : -bic <sequence_file_bic> ?"<<endl;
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
     if (sequence_file!=NULL)
	{
	  cerr<<" You use a model and not a sequence. Do not use -s <sequence_file>."<<endl; 
	  error=1;
	}
      if (sequence_mean_file!=NULL)
	{
	  cerr<<" You use a model and not a sequence. Do not use -sm <sequence_mean_file>."<<endl; 
	  error=1;
	}
      if (sequence_sum_file!=NULL)
	{
	  cerr<<" You use a model and not a sequence. Do not use -ss <sequence_sum_file>."<<endl; 
	  error=1;
	}
       if ((simu==1) && (nb_simu <=0) )
	{
	  cerr<<" Argument is bad defined : -simu <nb_simu>0> ?"<<endl;	
	  error=1;
	}
   }

  //Use 1 (Estimation of a DMM)
  if (model==0)
    {     
      if((SpM==0)&&(SpH==0)&&(Spl==0)&&(Poly==0)&&(PolyM==0)&&(Smax==0))
	{
	  cerr<<" Argument is missing : -SpM? -SpH? -Spl? -Poly? -PolyM? -Softmax?"<<endl;
	  error=1;
	}
      if (SpM+SpH+Spl+Poly+PolyM+Smax>1)
	{
	  cerr<<" You have to use ONE and only ONE of these: -SpM or -SpH or -Spl or -Poly or -PolyM or -Softmax."<<endl;
	  error=1;
	}
      if(((SpM==1)||(SpH==1)||(Spl==1))&&(ns==1))
	{
	  cerr<<" Option -n can not be used with  -SpM, -SpH, or -Spl."<<endl;
	  error=1;
	} 
      if(((SpM==1)||(SpH==1)||(Spl==1))&&(N<=1))
	{
	  cerr<<" Argument is missing : -N <Number of segments>1>?"<<endl;
	  error=1;
	} 
      if(((Spl==1)||(SpH==1))&&(Nars<1))
	{
	  cerr<<" Argument is missing : -Nar <Number of aller retour>0>?"<<endl;
	  error=1;
	}
      if(((Poly==1)||(PolyM==1)||(Smax==1)||(SpM==1))&&(Nars==1))
	{
	  cerr<<" You use Polynomial, Polynomial_M, Softmax_M or Splines_M. -Nar is useless."<<endl;
	  error=1;
	} 
      if(((Poly==1)||(PolyM==1)||(Smax==1))&&(Ns==1))
	{
	  cerr<<" You use Polynomial, Polynomial_M or Softmax_M. -N is useless."<<endl;
	  error=1;
	}
      if (output_file==NULL)
	{
	  cerr<<" Argument is missing : -out <basename> ?"<<endl;
	  error=1;
	}
      if (alphabet_file==NULL)
	{
	  cerr<<" Argument is missing : -a <alphabet_file> ?"<<endl;
	  error=1;
	}
      if ((sequence_file==NULL)&&(sequence_mean_file==NULL)&&(sequence_sum_file==NULL))
	{
	  cerr<<" Argument is missing : -s <sequence_file> ? -sm <sequence_mean_file> ? -ss <sequence_sum_file> ?"<<endl;
	  error=1;
	}    
      if (order<0)
	{
	  cerr<<" Argument is bad defined : -order <order>=0> ?"<<endl;	
	  error=1;
	}
      if (((SpM==1)||(Poly==1)||(PolyM==1)||(Smax==1))&&(degree<0))
	{
	  cerr<<" Argument is bad defined : -deg <degree>=0> ?"<<endl;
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
	  cerr<<" Argument is bad defined : -deg <degree>0> ?"<<endl;
	  error=1;
	}   
      if ((slaw==1)&&((in_l<0)||(out_l<0)))
	{
	  cerr<<" Argument is bad defined : -slaw <in_l>=0> <out_l>=0> ?"<<endl;
	  error=1;
	}
      if ((slaw==1)&&(in_l>0)&&(out_l>0)&&(in_l>out_l))
	{
	  cerr<<" Argument is bad defined : -slaw <in_l>=0> <out_l>=0> with in_l <= out_l ?"<<endl;
	  error=1;
	}
      if ((sdist==1)&&((in_d==-1)||(out_d==-1)))
	{
	  cerr<<" Argument is bad defined : -sdist <in_d>=0> <out_d>=0> ?"<<endl;
	  error=1;
	}
      if ((sdist==1)&&(in_d>0)&&(out_d>0)&&(in_d>out_d))
	{
	  cerr<<" Argument is bad defined : -sdist <in_d>=0> <out_d>=0> with in_d <= out_d ?"<<endl;
	  error=1;
	}
      if ((R==1)&&((in_R==-1)||(out_R==-1)||(s1R==0)))
	{
	  cerr<<" Argument is bad defined : -R <s1R>0> <in_R>=0> <out_R>=0> ?"<<endl;
	  error=1;
	}
      if ((R==1)&&(in_R>0)&&(out_R>0)&&(in_R>out_R))
	{
	  cerr<<" Argument is bad defined : -R <in_d>=0> <out_R>=0> with in_R <= out_R ?"<<endl;
	  error=1;
	}
      if ((A==1)&&((in_A==-1)||(out_A==-1)||(s1A==0)))
	{
	  cerr<<" Argument is bad defined : -A <s1A>0> <in_A>=0> <out_A>=0> ?"<<endl;
	  error=1;
	}
      if ((A==1)&&(in_A>0)&&(out_A>0)&&(in_A>out_A))
	{
	  cerr<<" Argument is bad defined : -A <in_d>=0> <out_A>=0> with in_A <= out_A ?"<<endl;
	  error=1;
	}
      if ((M==1)&&((in_M==-1)||(out_M==-1)||(s1M==0)))
	{
	  cerr<<" Argument is bad defined : -M <s1M>0> <in_M>=0> <out_M>=0> ?"<<endl;
	  error=1;
	}
      if ((M==1)&&(in_M>0)&&(out_M>0)&&(in_M>out_M))
	{
	  cerr<<" Argument is bad defined : -M <in_d>=0> <out_M>=0> with in_M <= out_M ?"<<endl;
	  error=1;
	}
      if ((lb==1)&&((in_lb==-1)||(out_lb==-1)||(s1lb==0)))
	{
	  cerr<<" Argument is bad defined : -lb <s1lb>0> <in_lb>=0> <out_lb>=0> ?"<<endl;
	  error=1;
	}
      if ((lb==1)&&(in_lb>0)&&(out_lb>0)&&(in_lb>out_lb))
	{
	  cerr<<" Argument is bad defined : -lb <in_d>=0> <out_lb>=0> with in_lb <= out_lb ?"<<endl;
	  error=1;
	}
      if ((r==1)&&((in_r==-1)||(out_r==-1)||(s1r==0)))
	{
	  cerr<<" Argument is bad defined : -r <s1r>0> <in_r>=0> <out_r>=0> ?"<<endl;
	  error=1;
	}
      if ((r==1)&&(in_r>0)&&(out_r>0)&&(in_r>out_r))
	{
	  cerr<<" Argument is bad defined : -r <in_d>=0> <out_r>=0> with in_r <= out_r ?"<<endl;
	  error=1;
	}
      if((model_size==0)&&(model_size_file==NULL)&&(ns==1))
	{
	  cerr<<" Argument is missing : -n <model_size_file> ?"<<endl;
	  error=1;
	}
      if((ns==1)&&(model_size<=0)&&(model_size_file==NULL))
	{
	  cerr<<" Argument is bad defined : -n <model_size>0> ?"<<endl;
	  error=1;
	}
      if((sequence_file_l==NULL)&&(l==1))
	{
	  cerr<<" Argument is missing : -l <sequence_file_l> ?"<<endl;
	  error=1;
	}
      if((sequence_file_aic==NULL)&&(aic==1))
	{
	  cerr<<" Argument is missing : -aic <sequence_file_aic> ?"<<endl;
	  error=1;
	}
      if((sequence_file_bic==NULL)&&(bic==1))
	{
	  cerr<<" Argument is missing : -bic <sequence_file_bic> ?"<<endl;
	  error=1;
	}      
      if ((simu==1) && (nb_simu <=0) )
	{
	  cerr<<" Argument is bad defined : -simu <nb_simu>0> ?"<<endl;	
	  error=1;
	}
    
    }
  if (error==1)
    {
      cerr<<" DRIMM -h for help."<<endl;
      return 1;
    }

  //=========//
  // Program //
  //=========//
  
  Translator alpha(alphabet_file);
  short alphabet_size = alpha.tell_alphabet_size();
 
  //=========================
  // Without model_file
  //=========================
  if(model==0)
    {  	
    	       
      // Initialization of model sizes
      if(ns==1)
	{ 
	  if(model_size_file==NULL)
	    {
	      n = new long [1];
	      n[0] = model_size;
	    }
	  else
	    {
	      i=0;	 
	      ifstream msf(model_size_file);
	      while(!msf.eof())
		{
		  msf>>z;
		  i++;
		}
	      msf.close();
	      long nalloc=i;
	      n = new long [nalloc];
	      i=0;	      
	      ifstream msf2(model_size_file);
	      //DRIMM 2.7: at most nalloc values, and only the values actually read are
	      //counted (nms), to check that there is one model size by sequence
	      while((i<nalloc)&&(msf2>>n[i]))
		{
		  i++;
		}
	      nms=i;
	      msf2.close();	      
	    }
	}
      //=======================================
      // No mean in sequences of sequence_file
      //=======================================
      if(fs==1)
	{
	  const SequenceSet seq(sequence_file, alphabet_file, order);  
	  int i,j,k;
	  int nbs=seq.tell_nb_sequence();
	  int nbs2; 
	  if (ns == 1)
	    {
	      if (model_size_file!=NULL)
		{
		  // ATTENTION : VERIFIER NB SEQ (sequences_file) = NB TAILLES (model_size_file)
		  // cout<<"Number of sequences and number of model sizes are different. "<<endl;
		  //DRIMM 2.7: n[j] was read beyond the end of n (heap-buffer-overflow)
		  if (nms<nbs)
		    {
		      cerr<<" "<<model_size_file<<" contains "<<nms<<" model size(s) for "<<nbs<<" sequences."<<endl;
		      exit(1);
		    }
		}
	      else
		{
		  //DRIMM 2.7: n had only one element (heap-buffer-overflow with several sequences)
		  delete[] n;
		  n = new long [nbs];
		  for(i=0;i<nbs;i++)
		    {
		      n[i] = model_size ; 
		    }
		}
	    }
	  else
	    {
	      n = new long [nbs];
	      for(j=0;j<nbs;j++)
		{
		  n[j] = seq(j).tell_length() -1 ;
		}
	    }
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
		  if(ns==1)
		    {
		      cout<<"Model size = "<<n[j]<<endl;	
		    }
		  else
		    {
		      cout<<"Model size = "<<seq(j).tell_length()-1<<endl;
		    }
		  cout<<"Order = "<<order<<endl;
		  if ((SpM==1)||(Poly==1)||(PolyM==1)||(Smax==1))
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
 	      Drifting_Markov * DMM=NULL;
	      if(ns==1)
		{
		  if (Poly==1)
		    {
		        DMM = new Polynomial(seq(j), degree, n[j]); 
		     }
		  if (PolyM==1)
		    {
		      DMM = new Polynomial_M(seq(j), degree, n[j]); 	
		    }
		  if (Smax==1)
		    {
		      DMM = new Softmax_M(seq(j), degree, n[j]); 	
		    }
		  if (SpM==1)
		    {
		      DMM = new Splines_M(seq(j),degree,N, n[j]);	
		    }
		  if (SpH==1)
		    {
		      DMM = new Splines_H(seq(j),N,Nar, n[j]);
		    } 
		  if (Spl==1)
		    {
		      DMM = new Splines(seq(j),N,Nar, n[j]);
		    }
		}
	      else
		{
   		  if (Poly==1)
		    {
		      DMM = new Polynomial(seq(j), degree); 	
		    }
		  if (PolyM==1)
		    {
		      DMM = new Polynomial_M(seq(j), degree); 	
		    }
		  if (Smax==1)
		    {
		      DMM = new Softmax_M(seq(j), degree); 	
		    }
		  if (SpM==1)
		    {
		      DMM = new Splines_M(seq(j),degree,N);	
		    }
		  if (SpH==1)
		    {
		      DMM = new Splines_H(seq(j),N,Nar, 0);
		    } 
		  if (Spl==1)
		    {
		      DMM = new Splines(seq(j),N,Nar, 0);
		    }
		}
	      //========================================

	      if (L==1)  
		{ 
		  cout<<seq(j).tell_length()<<endl;

		  if (seq(j).tell_length() <= n[j] + 1)
		    {		      
		      cout<<"L ="<<setprecision(10)<<DMM->log_likelihood(seq(j))<<endl;
		    }
		  else
		    {
		      cout<<"No L : size of sequence "<<j<<" > model size"<<endl;
		    } 
		}
	      if (AIC==1) 
		{
		  if (seq(j).tell_length() <= n[j] + 1)
		    {		      
		      cout<<"AIC ="<<setprecision(10)<<DMM->AIC(seq(j))<<endl;
		    }
		  else
		    {
		      cout<<"No AIC : size of sequence "<<j<<" > model size"<<endl;
		    } 
		}
	      if (BIC==1) 
		{
		  if (seq(j).tell_length() <= n[j] + 1)
		    {		      
		      cout<<"BIC ="<<setprecision(10)<<DMM->BIC(seq(j))<<endl;
		    }
		  else
		    {
		      cout<<"No BIC : size of sequence "<<j<<" > model size"<<endl;
		    } 
		}
	      if (l==1)   
		{
		  const SequenceSet seq_l(sequence_file_l, alphabet_file, order);  
		  nbs2=seq_l.tell_nb_sequence();
		  for(k=0;k<nbs2;k++)
		    {
		      if (seq_l(k).tell_length() <= n[j] + 1)
			{		      
			  cout<<seq_l.tell_seq_name(k)<<" : ";
			  cout<<"l ="<<setprecision(10)<<DMM->log_likelihood(seq_l(k))<<endl;
			}
		      else
			{
			  cout<<"No l : size of sequence "<<k<<" > model size"<<endl;
			} 
		      
		    }		    
		}
	      if (aic==1) 
		{
		  const SequenceSet seq_aic(sequence_file_aic, alphabet_file, order);  
		  nbs2=seq_aic.tell_nb_sequence();
		  for(k=0;k<nbs2;k++)
		    {
		      if (seq_aic(k).tell_length() <= n[j] + 1)
			{		      
			  cout<<seq_aic.tell_seq_name(k)<<" : ";
			  cout<<"aic ="<<setprecision(10)<<DMM->AIC(seq_aic(k))<<endl;
			}
		      else
			{
			  cout<<"No aic : size of sequence "<<k<<" > model size"<<endl;
			} 
		    }
		}
	      if (bic==1) 
		{
		  const SequenceSet seq_bic(sequence_file_bic, alphabet_file, order);  
		  nbs2=seq_bic.tell_nb_sequence();
		  for(k=0;k<nbs2;k++)
		    {
		      if (seq_bic(k).tell_length() <= n[j] + 1)
			{		      
			  cout<<seq_bic.tell_seq_name(k)<<" : ";
			  cout<<"bic ="<<setprecision(10)<<DMM->BIC(seq_bic(k))<<endl;
			}
		      else
			{
			  cout<<"No bic : size of sequence "<<k<<" > model size"<<endl;
			} 
		    }
		}
	      if (law==1) 
		{
		  DMM->proba_stat_evol(j,output_file);
		} 
	      if (dist==1) 
		{
		  DMM->distrib_evol(j,output_file);
		} 
	      if (slaw==1) 
		{
		  if ((0<=in_l)&&(in_l<out_l)&&(out_l<= n[j]))
		    {
		      DMM->proba_stat_evol(j,in_l,out_l,output_file);
		    } 
		  else
		    {
		      cout<<"No stationary laws : in_l and/or out_l bad defined"<<endl;
		    }
		}
	      if (sdist==1) 
		{
		  if ((0<=in_d)&&(in_d<out_d)&&(out_d<= n[j]))
		    {
		      DMM->distrib_evol(j,in_d,out_d,output_file);
		    } 
		  else
		    {
		      cout<<"No distributions : in_d and/or out_d bad defined"<<endl;
		    }
		}
	      if (R==1) 
		{
		  if ((0<=in_R)&&(in_R<=out_R)&&(out_R<=n[j])&&(s1R<=alphabet_size))
		    {
		      DMM->R(j,in_R,out_R,s1R,output_file);
		    } 
		  else
		    {
		      cout<<"No R : in_R and/or out_R and/or s1R bad defined"<<endl;
		    } 
		}
	      if (A==1) 
		{
		  if ((0<=in_A)&&(in_A<=out_A)&&(out_A<=n[j])&&(s1A<=alphabet_size))
		    {
		      DMM->A(j,in_A,out_A,s1A,output_file);
		    } 
		  else
		    {
		      cout<<"No A : in_A and/or out_A and/or s1A bad defined"<<endl;
		    } 
		}
	      if (M==1) 
		{
		  if ((0<=in_M)&&(in_M<=out_M)&&(out_M<=n[j])&&(s1M<=alphabet_size))
		    {
		      DMM->M(j,in_M,out_M,s1M,output_file);
		    } 
		  else
		    {
		      cout<<"No M : in_M and/or out_M and/or s1M bad defined"<<endl;
		    } 
		}
	      if (lb==1) 
		{
		  if ((0<=in_lb)&&(in_lb<=out_lb)&&(out_lb<=n[j])&&(s1lb<=alphabet_size))
		    {
		      DMM->lb(j,in_lb,out_lb,s1lb,output_file);
		    } 
		  else
		    {
		      cout<<"No lb : in_lb and/or out_lb and/or s1lb bad defined"<<endl;
		    } 
		}
	      if (r==1) 
		{
		  if ((0<=in_r)&&(in_r<=out_r)&&(out_r<=n[j])&&(s1r<=alphabet_size))
		    {
		      DMM->r(j,in_r,out_r,s1r,output_file);
		    } 
		  else
		    {
		      cout<<"No r : in_r and/or out_r and/or s1r bad defined"<<endl;
		    } 
		}

	      //++++++++++++++++++++++++
	      //Configuration files
	      //Polynomial method = 0
	      //Splines_M method = 1
	      //Splines_H method = 2
	      //Splines method = 3
	      //Polynomial_M method = 4
	      //Softmax_M method = 5
	      
	      ostringstream oss;
	      oss << output_file <<".config_"<<j<<".out";
	      
	      string conf=oss.str(); 
	      const char * config= conf.c_str();

	      // const char * config = oss.str().c_str();
	      ofstream cf(config);
	      DMM->config_file(cf);
	      cf.close(); 

	      if(VERBOSE)
		{
		  cout<<"Output file: "<< output_file <<".config_"<<j<<".out"<<endl;
		}
	      //++++++++++++++++++++++++

	      //Transition matrix file
	      if (PI==1)
		{
		  ostringstream pits;
		  pits<< output_file <<".Pit_"<<j<<".out";
		  
		  string pitr= pits.str();
		  const char * pitrans=pitr.c_str();

		  int compt;
		  int len=DMM->length()+1;
		  ofstream pit(pitrans);
		  int pas= len/10000 +1; //"+1" for sequence size smaller than 10000
		  for(compt=0;compt<len;compt=compt+pas)
		    {
		      DMM->print_Pit((long)(compt), pit);
		    }
		  pit.close();
		  if(VERBOSE)
		    {
		      cout<<"Output file: "<< output_file <<".Pit_"<<j<<".out"<<endl;		 
		    }
		}

	      //Simulation files
	      if (simu==1)
		{ 
		  ostringstream oss3;
		  oss3<< output_file <<".simulation_"<<j<<".out";
		  string simu = oss3.str();
		  const char * simul=simu.c_str();
		  ofstream sim(simul);
		  for (k=0;k<nb_simu;k++)
		    {
		      sim<<">simulation "<<k<<endl;
		      DMM->simulation(alphabet_file,sim);
		      sim<<endl;
		    }
		  sim.close(); 
		  if(VERBOSE)
		    {
		      cout<<"Output file: "<< output_file <<".simulation_"<<j<<".out"<<endl;
		    }
		}

	      delete DMM;
	    }
	} 
 
      //=====================================
      // Mean in sequences of sequence_file
      //=====================================
      if (fsm==1)
	{
	  const SequenceSet seqset(sequence_mean_file, alphabet_file, order);  
	  int i,k;
	  int nbs=seqset.tell_nb_sequence();
	  int nbs2;
	  if (ns == 1)
	    {
	      if (model_size_file!=NULL)
		{
		  // ATTENTION : VERIFIER NB SEQ (sequences_file) = NB TAILLES (model_size_file)
		  // cout<<"Number of sequences and number of model sizes are different. "<<endl;
		  //DRIMM 2.7: n[j] was read beyond the end of n (heap-buffer-overflow)
		  if (nms<nbs)
		    {
		      cerr<<" "<<model_size_file<<" contains "<<nms<<" model size(s) for "<<nbs<<" sequences."<<endl;
		      exit(1);
		    }
		}
	      else
		{
		  //DRIMM 2.7: n had only one element (heap-buffer-overflow with several sequences)
		  delete[] n;
		  n = new long [nbs];
		  for(i=0;i<nbs;i++)
		    {
		      n[i] = model_size ; 
		    }
		}
	    }
	  // //Checking sequence sizes
	  // int s=seqset(0).tell_length();
	  // int same=1;	 
	  // for(i=1;i<nbs;i++)
	  //   {
	  //     same+=(seqset(i).tell_length()== (long)(s));
	  //   }
	  // if (same!=nbs)
	  //   {
	  //     cerr<<"Sequences of <sequence_mean_file> have not the same size."<<endl;
	  //     return 1;
	  //   }


	  if (ns==1) {check_model_sizes(seqset, n, "-sm");}

	  //========================================
	  //Estimation of a DMM on all the sequence
	  //different methods
	  Drifting_Markov * DMM=NULL;
	  if(ns==1)
	    {
	      if (Poly==1)
		{
		  DMM = new Polynomial(seqset, degree, n); 	
		}
	      if (PolyM==1)
		{
		  DMM = new Polynomial_M(seqset, degree, n); 	
		}
	      if (Smax==1)
		{
		  DMM = new Softmax_M(seqset, degree, n); 	
		}
	      if (SpM==1)
		{
		  DMM = new Splines_M(seqset,degree,N, n);	
		}
	      if (SpH==1)
		{
		  DMM = new Splines_H(seqset,N,Nar, n);
		} 
	      if (Spl==1)
		{
		  DMM = new Splines(seqset,N,Nar, n);
		}
	    }
	  else
	    {
	      if (Poly==1)
		{
		  DMM = new Polynomial(seqset, degree); 	
		}
	      if (PolyM==1)
		{
		  DMM = new Polynomial_M(seqset, degree); 	
		}
	      if (Smax==1)
		{
		  DMM = new Softmax_M(seqset, degree); 	
		}
	      if (SpM==1)
		{
		  DMM = new Splines_M(seqset,degree,N);	
		}
	      if (SpH==1)
		{
		  DMM = new Splines_H(seqset,N,Nar, NULL);
		} 
	      if (Spl==1)
		{
		  DMM = new Splines(seqset,N,Nar, NULL);
		}
	    }
	  //========================================
	  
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
	      //cout<<"Sequences size = "<<seqset(0).tell_length()<<endl;
	      cout<<"Model size = "<<DMM->length() <<endl;
	      cout<<"Order = "<<order<<endl;
	      if ((SpM==1)||(Poly==1)||(PolyM==1)||(Smax==1))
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
	  
	  //DRIMM 2.8.4: size n_h of the chain of each sequence for L, AIC and BIC, as in drimmR:
	  //the transitions of a sequence of size n_h are at the positions t/n_h, as for the
	  //estimation. Without -n: relative positions, n_h = (length of the sequence) - 1.
	  //With -n <model_size>: n_h = model size n for all the sequences (absolute positions).
	  //With -n <model_size_file>: n_h = size given for the sequence h of <sequence_mean_file>;
	  //then -l, -aic and -bic can not be used (the sizes of their sequences are unknown).
	  long * nh = new long [nbs];
	  for(k=0;k<nbs;k++)
	    {
	      if (ns==1) {nh[k]=n[k];}
	      else {nh[k]=(seqset(k).tell_length()>2) ? seqset(k).tell_length()-1 : 1;}
	    }
	  bool sizes_file=((ns==1)&&(model_size_file!=NULL));

	  if (L==1)  
	    {	   
	      for(k=0;k<nbs;k++)
		{
		  if (seqset(k).tell_length() <= DMM->length()+1) 
		    {		      
		      cout<<seqset.tell_seq_name(k)<<" : ";
		      cout<<"L ="<<setprecision(10)<<DMM->log_likelihood(seqset(k),nh[k])<<endl;
		    }
		  else
		    {
		      cout<<"No L : size of sequence "<<k<<" > model size"<<endl;
		    } 
		}
	    }
	  
	  
	  if (AIC==1)  
	    {	   
	      for(k=0;k<nbs;k++)
		{
		  if (seqset(k).tell_length() <=  DMM->length() +1)
		    {		      
		      cout<<seqset.tell_seq_name(k)<<" : ";
		      cout<<"AIC ="<<setprecision(10)<<DMM->AIC(seqset(k),nh[k])<<endl;
		    }
		  else
		    {
		      cout<<"No AIC : size of sequence "<<k<<" > model size"<<endl;
		    } 
		}
	    }
	  
	  if (BIC==1)  
	    {	   
	      for(k=0;k<nbs;k++)
		{
		  if (seqset(k).tell_length() <=  DMM->length() +1)
		    {		      
		      cout<<seqset.tell_seq_name(k)<<" : ";
		      cout<<"BIC ="<<setprecision(10)<<DMM->BIC(seqset(k),nh[k])<<endl;
		    }
		  else
		    {
		      cout<<"No BIC : size of sequence "<<k<<" > model size"<<endl;
		    } 
		}
	    }

	

	  if (l==1)   
	    {
	      const SequenceSet seq_l(sequence_file_l, alphabet_file, order);  
	      nbs2=seq_l.tell_nb_sequence();
	      for(k=0;k<nbs2;k++)
		{
		  if (sizes_file)
		    {
		      cout<<"No l : model sizes given by a file (-n), use -L"<<endl;
		    }
		  else if (seq_l(k).tell_length() <=  DMM->length() +1 || ns==0)
		    {		      
		      cout<<seq_l.tell_seq_name(k)<<" : ";
		      long nhk = (ns==1) ? DMM->length() : ((seq_l(k).tell_length()>2) ? seq_l(k).tell_length()-1 : 1);
		      cout<<"l ="<<setprecision(10)<<DMM->log_likelihood(seq_l(k),nhk)<<endl;
		    }
		  else
		    {
		      cout<<"No l : size of sequence "<<k<<" > model size"<<endl;
		    } 
		}
	    }
	  if (aic==1) 
	    {
	      const SequenceSet seq_aic(sequence_file_aic, alphabet_file, order);  
	      nbs2=seq_aic.tell_nb_sequence();
	      for(k=0;k<nbs2;k++)
		{
		  if (sizes_file)
		    {
		      cout<<"No aic : model sizes given by a file (-n), use -AIC"<<endl;
		    }
		  else if (seq_aic(k).tell_length() <=  DMM->length() +1 || ns==0)
		    {		      
		      cout<<seq_aic.tell_seq_name(k)<<" : ";
		      long nhk = (ns==1) ? DMM->length() : ((seq_aic(k).tell_length()>2) ? seq_aic(k).tell_length()-1 : 1);
		      cout<<"aic ="<<setprecision(10)<<DMM->AIC(seq_aic(k),nhk)<<endl;
		    }
		  else
		    {
		      cout<<"No aic : size of sequence "<<k<<" > model size"<<endl;
		    } 
		}
	    }
	  if (bic==1) 
	    {
	      const SequenceSet seq_bic(sequence_file_bic, alphabet_file, order);  
	      nbs2=seq_bic.tell_nb_sequence();
	      for(k=0;k<nbs2;k++)
		{
		  if (sizes_file)
		    {
		      cout<<"No bic : model sizes given by a file (-n), use -BIC"<<endl;
		    }
		  else if (seq_bic(k).tell_length() <=  DMM->length() +1 || ns==0)
		    {		      
		      cout<<seq_bic.tell_seq_name(k)<<" : ";
		      long nhk = (ns==1) ? DMM->length() : ((seq_bic(k).tell_length()>2) ? seq_bic(k).tell_length()-1 : 1);
		      cout<<"bic ="<<setprecision(10)<<DMM->BIC(seq_bic(k),nhk)<<endl;
		    }
		  else
		    {
		      cout<<"No bic : size of sequence "<<k<<" > model size"<<endl;
		    } 
		}
	    }
	  if (law==1) 
	    {
	      DMM->proba_stat_evol(0,output_file);
	    } 
	  if (slaw==1) 
	    {
	      //  if ((0<=in)&&(in<out)&&(out<seqset(0).tell_length()))
	      if ((0<=in_l)&&(in_l<out_l)&&(out_l<=DMM->length()))
		{
		  DMM->proba_stat_evol(0,in_l,out_l,output_file);
		} 
	      else
		{
		  cout<<"No stationary laws : in_l and/or out_l bad defined"<<endl;
		}
	    }
	  if (dist==1) 
	    {
	      DMM->distrib_evol(0,output_file);
	    } 
	  if (sdist==1) 
	    {
	      //if ((0<=in)&&(in<out)&&(out<seqset(0).tell_length()))
	      if ((0<=in_d)&&(in_d<out_d)&&(out_d<=DMM->length()))
		{
		  DMM->distrib_evol(0,in_d,out_d,output_file);
		} 
	      else
		{
		  cout<<"No distributions : in_d and/or out_d bad defined"<<endl;
		}
	    }	  
	  if (R==1) 
	    {
	      if ((0<=in_R)&&(in_R<=out_R)&&(out_R<=DMM->length())&&(s1R<=alphabet_size))
		{
		  DMM->R(0,in_R,out_R,s1R,output_file);
		} 
	      else
		{
		  cout<<"No R : in_R and/or out_R and/or s1R bad defined"<<endl;
		} 
	    }
	  if (A==1) 
	    {
	      if ((0<=in_A)&&(in_A<=out_A)&&(out_A<=DMM->length())&&(s1A<=alphabet_size))
		{
		  DMM->A(0,in_A,out_A,s1A,output_file);
		} 
	      else
		{
		  cout<<"No A : in_A and/or out_A and/or s1A bad defined"<<endl;
		} 
	    }
	  if (M==1) 
	    {
	      if ((0<=in_M)&&(in_M<=out_M)&&(out_M<=DMM->length())&&(s1M<=alphabet_size))
		{
		  DMM->M(0,in_M,out_M,s1M,output_file);
		} 
	      else
		{
		  cout<<"No M : in_M and/or out_M and/or s1M bad defined"<<endl;
		} 
	    }
	  if (lb==1) 
	    {
	      if ((0<=in_lb)&&(in_lb<=out_lb)&&(out_lb<=DMM->length())&&(s1lb<=alphabet_size))
		{
		  DMM->lb(0,in_lb,out_lb,s1lb,output_file);
		} 
	      else
		{
		  cout<<"No lb : in_lb and/or out_lb and/or s1lb bad defined"<<endl;
		} 
	    }
	  if (r==1) 
	    {
	      if ((0<=in_r)&&(in_r<=out_r)&&(out_r<=DMM->length())&&(s1r<=alphabet_size))
		{
		  DMM->r(0,in_r,out_r,s1r,output_file);
		} 
	      else
		{
		  cout<<"No r : in_r and/or out_r and/or s1r bad defined"<<endl;
		} 
	    }
	  
	  //++++++++++++++++++++++++
	  //Configuration file
	  //Polynomial method = 0
	  //Splines_M method = 1
	  //Splines_H method = 2
	  //Splines method = 3
	  //Polynomial_M method = 4
	      //Softmax_M method = 5
	  ostringstream oss;
	  oss<< output_file <<".config_sm.out";
	  string conf = oss.str();
	  const char * config=conf.c_str();
	  ofstream cf(config);
	  DMM->config_file(cf);
	  cf.close(); 
	  if(VERBOSE)
	    {	   
	      cout<<"Output file: "<< output_file <<".config_sm.out"<<endl;
	    }
	  //++++++++++++++++++++++++

	  //Transition matrix file
	  if (PI==1)
	    {
	      ostringstream pits;
	      pits<< output_file <<".Pit_sm.out";
	      string pitr = pits.str();
	      const char * pitrans=pitr.c_str();

	      int compt;
	      int len=DMM->length()+1;
	      ofstream pit(pitrans);
	      int pas= len/10000 +1; //"+1" for sequence size smaller than 10000
	      for(compt=0;compt<len;compt=compt+pas)
		{
		  DMM->print_Pit((long)(compt), pit);
		}
	      pit.close();  
	      if(VERBOSE)
		{	    
	      cout<<"Output file: "<< output_file <<".Pit_sm.out"<<endl;
		}
	    }
	  
	  //Simulation file
	  if (simu==1)
	    {
	      ostringstream oss3;
	      oss3<< output_file <<".simulation_sm.out";
	      string simu = oss3.str();
	      const char * simul=simu.c_str();
	      ofstream sim(simul);
	      for (k=0;k<nb_simu;k++)
		{
		  sim<<">simulation "<<k<<endl;
		  DMM->simulation(alphabet_file,sim);
		  sim<<endl;
		}
	      sim.close();  
	      if(VERBOSE)
		{
		  cout<<"Output file: "<< output_file <<".simulation_sm.out"<<endl;
		}
	    }

	  //DRIMM 2.7: the DMM was not deleted (memory leak)
	  delete[] nh;
	  delete DMM;
	}
      //=====================================
      // Sum in sequences of sequence_file
      //=====================================
      if (fss==1)
	{
	  const SequenceSet seqset(sequence_sum_file, alphabet_file, order);  
	  int i,k;
	  int nbs=seqset.tell_nb_sequence();
	  int nbs2;
	  //DRIMM 2.8.4: size n_h of the chain of each sequence, as fit_dmm(fit.method = "sum") in
	  //drimmR. A sequence X_0 .. X_m is (the beginning of) a sample path of a chain of size
	  //n_h >= m, its transitions are at the positions t/n_h. Without -n: n_h = n = (length of
	  //the longest sequence) - 1 for all the sequences (absolute positions: the sequences are
	  //beginnings of chains of the same size n); 2.8.3 and before used n_h = m (each sequence
	  //normalized by its own size) for the estimation, but t/n for the log-likelihood.
	  //With -n <model_size>: n_h = n. With -n <model_size_file>: n_h given for each sequence.
	  if ((ns==1)&&(model_size_file!=NULL))
	    {
	      if (nms<nbs)
		{
		  cerr<<" "<<model_size_file<<" contains "<<nms<<" model size(s) for "<<nbs<<" sequences."<<endl;
		  exit(1);
		}
	    }
	  else
	    {
	      long nmax=model_size;
	      if (ns==0)
		{
		  nmax=1;
		  for(i=0;i<nbs;i++)
		    {
		      if (seqset(i).tell_length()-1>nmax) {nmax=seqset(i).tell_length()-1;}
		    }
		}
	      delete[] n;
	      n = new long [nbs];
	      for(i=0;i<nbs;i++)
		{
		  n[i] = nmax ;
		}
	    }
	  check_model_sizes(seqset, n, "-ss");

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
	      cout<<"Sequences = "<<sequence_sum_file<<endl;
	      cout<<"Order = "<<order<<endl;
	      if ((SpM==1)||(Poly==1)||(PolyM==1)||(Smax==1))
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
	  Drifting_Markov * DMM=NULL;
	  if (Poly==1)
	    {
	      DMM = new Polynomial(degree, seqset, n);
	    }
	  if (PolyM==1)
	    {
	      DMM = new Polynomial_M(degree, seqset, n);
	    }
	  if (Smax==1)
	    {
	      DMM = new Softmax_M(degree, seqset, n);
	    }
	  if (SpM==1)
	    {
	      DMM = new Splines_M(degree,seqset,N, n);
	    }
	  if (SpH==1)
	    {
	      DMM = new Splines_H(N,seqset,Nar, n);
	    }
	  if (Spl==1)
	    {
	      DMM = new Splines(N,seqset,Nar, n);
	    }
	  //========================================

	     
	  //DRIMM 2.8.4: L, AIC and BIC of each sequence with its size n_h (see -ss in the help);
	  //-l, -aic and -bic use the model size n, and can not be used with -n <model_size_file>.
	  bool sizes_file=((ns==1)&&(model_size_file!=NULL));

	  if (L==1)  
	    {	   
	      for(k=0;k<nbs;k++)
		{
		  if (seqset(k).tell_length() <=  DMM->length()+1)
		    {		      
		      cout<<seqset.tell_seq_name(k)<<" : ";
		      cout<<"L ="<<setprecision(10)<<DMM->log_likelihood(seqset(k),n[k])<<endl;
		    }
		  else
		    {
		      cout<<"No L : size of sequence "<<k<<" > model size"<<endl;
		    } 
		}
	    }

	  
	  if (AIC==1)  
	    {	   
	      for(k=0;k<nbs;k++)
		{
		  if (seqset(k).tell_length() <=  DMM->length() +1)
		    {		      
		      cout<<seqset.tell_seq_name(k)<<" : ";
		      cout<<"AIC ="<<setprecision(10)<<DMM->AIC(seqset(k),n[k])<<endl;
		    }
		  else
		    {
		      cout<<"No AIC : size of sequence "<<k<<" > model size"<<endl;
		    } 
		}
	    }

	  if (BIC==1)  
	    {	   
	      for(k=0;k<nbs;k++)
		{
		  if (seqset(k).tell_length() <=  DMM->length() +1)
		    {		      
		      cout<<seqset.tell_seq_name(k)<<" : ";
		      cout<<"BIC ="<<setprecision(10)<<DMM->BIC(seqset(k),n[k])<<endl;
		    }
		  else
		    {
		      cout<<"No BIC : size of sequence "<<k<<" > model size"<<endl;
		    } 
		}
	    }
       

	  if (l==1)   
	    {
	      const SequenceSet seq_l(sequence_file_l, alphabet_file, order);  
	      nbs2=seq_l.tell_nb_sequence();
	      for(k=0;k<nbs2;k++)
		{
		  if (sizes_file)
		    {
		      cout<<"No l : model sizes given by a file (-n), use -L"<<endl;
		    }
		  else if (seq_l(k).tell_length() <=  DMM->length() +1)
		    {		      
		      cout<<seq_l.tell_seq_name(k)<<" : ";
		      cout<<"l ="<<setprecision(10)<<DMM->log_likelihood(seq_l(k))<<endl;
		    }
		  else
		    {
		      cout<<"No l : size of sequence "<<k<<" > model size"<<endl;
		    } 
		}
	    }
	  if (aic==1) 
	    {
	      const SequenceSet seq_aic(sequence_file_aic, alphabet_file, order);  
	      nbs2=seq_aic.tell_nb_sequence();
	      for(k=0;k<nbs2;k++)
		{
		  if (sizes_file)
		    {
		      cout<<"No aic : model sizes given by a file (-n), use -AIC"<<endl;
		    }
		  else if (seq_aic(k).tell_length() <=  DMM->length() +1)
		    {		      
		      cout<<seq_aic.tell_seq_name(k)<<" : ";
		      cout<<"aic ="<<setprecision(10)<<DMM->AIC(seq_aic(k))<<endl;
		    }
		  else
		    {
		      cout<<"No aic : size of sequence "<<k<<" > model size"<<endl;
		    } 
		}
	    }
	  if (bic==1) 
	    {
	      const SequenceSet seq_bic(sequence_file_bic, alphabet_file, order);  
	      nbs2=seq_bic.tell_nb_sequence();
	      for(k=0;k<nbs2;k++)
		{
		  if (sizes_file)
		    {
		      cout<<"No bic : model sizes given by a file (-n), use -BIC"<<endl;
		    }
		  else if (seq_bic(k).tell_length() <=  DMM->length() +1)
		    {		      
		      cout<<seq_bic.tell_seq_name(k)<<" : ";
		      cout<<"bic ="<<setprecision(10)<<DMM->BIC(seq_bic(k))<<endl;
		    }
		  else
		    {
		      cout<<"No bic : size of sequence "<<k<<" > model size"<<endl;
		    } 
		}
	    }
	  if (law==1) 
	    {
	      DMM->proba_stat_evol(0,output_file);
	    } 
	  if (slaw==1) 
	    {
	      //if ((0<=in)&&(in<out)&&(out<seqset(0).tell_length()))
	      if ((0<=in_l)&&(in_l<out_l)&&(out_l<=DMM->length()))
		{
		  DMM->proba_stat_evol(0,in_l,out_l,output_file);
		} 
	      else
		{
		  cout<<"No stationary laws : in_l and/or out_l bad defined"<<endl;
		}
	    }
	  if (dist==1) 
	    {
	      DMM->distrib_evol(0,output_file);
	    } 
	  if (sdist==1) 
	    {
	      //if ((0<=in)&&(in<out)&&(out<seqset(0).tell_length()))
	      if ((0<=in_d)&&(in_d<out_d)&&(out_d<=DMM->length()))
		{
		  DMM->distrib_evol(0,in_d,out_d,output_file);
		} 
	      else
		{
		  cout<<"No distributions : in_d and/or out_d bad defined"<<endl;
		}
	    }	  
	  if (R==1) 
	    {
	      if ((0<=in_R)&&(in_R<=out_R)&&(out_R<=DMM->length())&&(s1R<=alphabet_size))
		{
		  DMM->R(0,in_R,out_R,s1R,output_file);
		} 
	      else
		{
		  cout<<"No R : in_R and/or out_R and/or s1R bad defined"<<endl;
		} 
	    }
	  if (A==1) 
	    {
	      if ((0<=in_A)&&(in_A<=out_A)&&(out_A<=DMM->length())&&(s1A<=alphabet_size))
		{
		  DMM->A(0,in_A,out_A,s1A,output_file);
		} 
	      else
		{
		  cout<<"No A : in_A and/or out_A and/or s1A bad defined"<<endl;
		} 
	    }
	  if (M==1) 
	    {
	      if ((0<=in_M)&&(in_M<=out_M)&&(out_M<=DMM->length())&&(s1M<=alphabet_size))
		{
		  DMM->M(0,in_M,out_M,s1M,output_file);
		} 
	      else
		{
		  cout<<"No M : in_M and/or out_M and/or s1M bad defined"<<endl;
		} 
	    }
	  if (lb==1) 
	    {
	      if ((0<=in_lb)&&(in_lb<=out_lb)&&(out_lb<=DMM->length())&&(s1lb<=alphabet_size))
		{
		  DMM->lb(0,in_lb,out_lb,s1lb,output_file);
		} 
	      else
		{
		  cout<<"No lb : in_lb and/or out_lb and/or s1lb bad defined"<<endl;
		} 
	    }
	  if (r==1) 
	    {
	      if ((0<=in_r)&&(in_r<=out_r)&&(out_r<=DMM->length())&&(s1r<=alphabet_size))
		{
		  DMM->r(0,in_r,out_r,s1r,output_file);
		} 
	      else
		{
		  cout<<"No r : in_r and/or out_r and/or s1r bad defined"<<endl;
		} 
	    }
	  
	  //++++++++++++++++++++++++
	  //Configuration file
	  //Polynomial method = 0
	  //Splines_M method = 1
	  //Splines_H method = 2
	  //Splines method = 3
	  //Polynomial_M method = 4
	      //Softmax_M method = 5
	  ostringstream oss;
	  oss<< output_file <<".config_ss.out";
	  string conf = oss.str();
	  const char * config=conf.c_str();
	  ofstream cf(config);
	  DMM->config_file(cf);
	  cf.close();  
	  if(VERBOSE)
	    {
	      cout<<"Output file: "<< output_file <<".config_ss.out"<<endl;
	    }
	  //++++++++++++++++++++++++

	  //Transition matrix file
	  if (PI==1)
	    {
	      ostringstream pits;
	      pits<< output_file <<".Pit_ss.out";
	      string pitr = pits.str();
	      const char * pitrans=pitr.c_str();

	      int compt;
	      int len=DMM->length()+1;
	      ofstream pit(pitrans);
	      int pas= len/10000 +1; //"+1" for sequence size smaller than 10000
	      for(compt=0;compt<len;compt=compt+pas)
		{
		  DMM->print_Pit((long)(compt), pit);
		}
	      pit.close(); 
	      if(VERBOSE)
		{
		  cout<<"Output file: "<< output_file <<".Pit_ss.out"<<endl;
		}
	    }
	  
	  //Simulation file
	  if (simu==1)
	    {
	      ostringstream oss3;
	      oss3<< output_file <<".simulation_ss.out";
	      string simu = oss3.str();
	      const char * simul=simu.c_str();
	      ofstream sim(simul);
	      for (k=0;k<nb_simu;k++)
		{
		  sim<<">simulation "<<k<<endl;
		  DMM->simulation(alphabet_file,sim);
		  sim<<endl;
		}
	      sim.close();  
	      if(VERBOSE)
		{
		  cout<<"Output file: "<< output_file <<".simulation_ss.out"<<endl;
		}
	    }

	  //DRIMM 2.7: the DMM was not deleted (memory leak)
	  delete DMM;
	}

      //DRIMM 2.7: the model sizes were not freed (memory leak)
      delete[] n;
      n=NULL;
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
      Drifting_Markov * DMM=NULL;
      //int bad_model=0;	 
      int method=config_method(model_file); // checked (DRIMM 2.8)

      switch(method){
      case 0 : DMM = new Polynomial(model_file); break;
      case 4 : DMM = new Polynomial_M(model_file); break;
      case 5 : DMM = new Softmax_M(model_file); break;
      case 1 : DMM = new Splines_M(model_file); break;	
      case 2 :  DMM = new Splines_H(model_file); break;
      default :  DMM = new Splines(model_file); break; // method 3
      }

      // 	    	
      // 	  
      // if (Poly==1)
      // 	{
      // 	  if(method!=0)
      // 	    {
      // 	      cerr<<"Error: You do not use Polynomial method."<<endl;
      // 	      bad_model=1;
      // 	    }
      // 	  else
      // 	    {
      // 	      DMM = new Polynomial(model_file); 
      // 	    }	
      // 	} 
      // if (PolyM==1)
      // 	{
      // 	  if(method!=4)
      // 	    {
      // 	      cerr<<"Error: You do not use Polynomial_M method."<<endl;
      // 	      bad_model=1;
      // 	    }
      // 	  else
      // 	    {
      // 	      DMM = new Polynomial_M(model_file); 
      // 	    }	
      // 	}
      // if (SpM==1)
      // 	{
      // 	  if(method!=1)
      // 	    {
      // 	      cerr<<"Error: You do not use Splines_M method."<<endl;
      // 	      bad_model=1;
      // 	    }
      // 	  else
      // 	    {
      // 	      DMM = new Splines_M(model_file);	
      // 	    }
      // 	}
      // if (SpH==1)
      // 	{
      // 	  if(method!=2)
      // 	    {
      // 	      cerr<<"Error: You do not use Splines_H method."<<endl;
      // 	      bad_model=1;
      // 	    }
      // 	  else
      // 	    {
      // 	      DMM = new Splines_H(model_file);
      // 	    }
      // 	} 
      // if (Spl==1)
      // 	{
      // 	  if(method!=3)
      // 	    {
      // 	      cerr<<"Error: You do not use Splines method."<<endl;
      // 	      bad_model=1;
      // 	    }
      // 	  else
      // 	    {
      // 	      DMM = new Splines(model_file);
      // 	    }
      // 	}

      // if(bad_model==1)
      // 	{
      // 	  delete DMM;
      // 	  return 0;
      // 	}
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
	  cout<<"Sequence size = "<<DMM->length()+1<<endl;
	  cout<<"Model size = "<<DMM->length()<<endl;
	  cout<<"Order = "<<order<<endl;
	  // if ((SpM==1)||(Poly==1)||(PolyM==1)||(Smax==1))
	  //   {
	  //     cout<<"Degree = "<<DMM->degree()<<endl;
	  //   }
	  // if ((SpH==1)||(Spl==1))
	  //   {
	  //     cout<<"Degree = 3"<<endl;
	  //   }
	  if ((method==1)||(method==0)||(method==4)||(method==5))
	    {
	      cout<<"Degree = "<<DMM->degree()<<endl;
	    }
	  if ((method==3)||(method==2))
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
	      if (seq_l(k).tell_length() <=  DMM->length()+1)
		{		      
		  cout<<seq_l.tell_seq_name(k)<<" : ";
		  cout<<"l ="<<setprecision(10)<<DMM->log_likelihood(seq_l(k))<<endl;
		}
	      else
		{
		  cout<<"No l : size of sequence "<<k<<" > model size"<<endl;
		} 
	    }
	}
      if (aic==1) 
	{
	  const SequenceSet seq_aic(sequence_file_aic, alphabet_file, order);  
	  nbs2=seq_aic.tell_nb_sequence();
	  for(k=0;k<nbs2;k++)
	    {
	      if (seq_aic(k).tell_length() <=  DMM->length()+1)
		{		      
		  cout<<seq_aic.tell_seq_name(k)<<" : ";
		  cout<<"aic ="<<setprecision(10)<<DMM->AIC(seq_aic(k))<<endl;
		}
	      else
		{
		  cout<<"No aic : size of sequence "<<k<<" > model size"<<endl;
		} 
	    }
	}
      if (bic==1) 
	{
	  const SequenceSet seq_bic(sequence_file_bic, alphabet_file, order);  
	  nbs2=seq_bic.tell_nb_sequence();
	  for(k=0;k<nbs2;k++)
	    {
	      if (seq_bic(k).tell_length() <=  DMM->length()+1)
		{		      
		  cout<<seq_bic.tell_seq_name(k)<<" : ";
		  cout<<"bic ="<<setprecision(10)<<DMM->BIC(seq_bic(k))<<endl;
		}
	      else
		{
		  cout<<"No bic : size of sequence "<<k<<" > model size"<<endl;
		} 
	    }
	}
      if (law==1) 
	{
	  DMM->proba_stat_evol(j,output_file);
	} 
      if (slaw==1) 
	{
	  if ((0<=in_l)&&(in_l<out_l)&&(out_l<=DMM->length()))
	    {
	      DMM->proba_stat_evol(j,in_l,out_l,output_file);
	    } 
	  else
	    {
	      cout<<"No stationary laws : in_l and/or out_l bad defined"<<endl;
	    }
	}
      if (dist==1) 
	{
	  DMM->distrib_evol(j,output_file);
	} 
      if (sdist==1) 
	{
	  if ((0<=in_d)&&(in_d<out_d)&&(out_d<=DMM->length()))
	    {
	      DMM->distrib_evol(j,in_d,out_d,output_file);
	    } 
	  else
	    {
	      cout<<"No distributions : in_d and/or out_d bad defined"<<endl;
	    }
	}
      if (R==1) 
	{
	  if ((0<=in_R)&&(in_R<=out_R)&&(out_R<=DMM->length())&&(s1R<=alphabet_size))
	    {
	      DMM->R(j,in_R,out_R,s1R,output_file);
	    } 
	  else
	    {
	      cout<<"No R : in_R and/or out_R and/or s1R bad defined"<<endl;
	    } 
	}
      if (A==1) 
	{
	  if ((0<=in_A)&&(in_A<=out_A)&&(out_A<=DMM->length())&&(s1A<=alphabet_size))
	    {
	      DMM->A(j,in_A,out_A,s1A,output_file);
	    } 
	  else
	    {
	      cout<<"No A : in_A and/or out_A and/or s1A bad defined"<<endl;
	    } 
	}
       if (M==1) 
	{
	  if ((0<=in_M)&&(in_M<=out_M)&&(out_M<=DMM->length())&&(s1M<=alphabet_size))
	    {
	      DMM->M(j,in_M,out_M,s1M,output_file);
	    } 
	  else
	    {
	      cout<<"No M : in_M and/or out_M and/or s1M bad defined"<<endl;
	    } 
	}
       if (lb==1) 
	 {
	   if ((0<=in_lb)&&(in_lb<=out_lb)&&(out_lb<=DMM->length())&&(s1lb<=alphabet_size))
	     {
	       DMM->lb(j,in_lb,out_lb,s1lb,output_file);
	     } 
	   else
	     {
	       cout<<"No lb : in_lb and/or out_lb and/or s1lb bad defined"<<endl;
	     } 
	 }
       if (r==1) 
	 {
	   if ((0<=in_r)&&(in_r<=out_r)&&(out_r<=DMM->length())&&(s1r<=alphabet_size))
	     {
	       DMM->r(j,in_r,out_r,s1r,output_file);
	     } 
	   else
	     {
	       cout<<"No r : in_r and/or out_r and/or s1r bad defined"<<endl;
	     } 
	 }
       
      //++++++++++++++++++++++++
      //Configuration file
      ostringstream oss;
      oss<< output_file <<".config.out";
      string conf = oss.str();
      const char * config=conf.c_str();
      ofstream cf(config);
      DMM->config_file(cf);
      cf.close();  
      if(VERBOSE)
	{
	  cout<<"Output file: "<< output_file <<".config.out"<<endl;
	}
      //++++++++++++++++++++++++
	  	
      //Transition matrix file
      if (PI==1)
	{
	  ostringstream pits;
	  pits<< output_file <<".Pit.out";
	  string pitr = pits.str();
	  const char * pitrans=pitr.c_str();

	  int compt;
	  int len=DMM->length()+1;
	  ofstream pit(pitrans);
	  int pas= len/10000 +1; //"+1" for sequence size smaller than 10000
	  for(compt=0;compt<len;compt=compt+pas)
	    {
	      DMM->print_Pit((long)(compt), pit);
	    }
	  pit.close(); 
	  if(VERBOSE)
	    {
	      cout<<"Output file: "<< output_file <<".Pit.out"<<endl;
	    }
	}
	  
  
      //Simulation file
      if (simu==1)
	{
	  ostringstream oss3;
	  oss3<< output_file <<".simulation.out";
	  string simu = oss3.str();
	  const char * simul=simu.c_str();
	  ofstream sim(simul);
	  for (k=0;k<nb_simu;k++)
	    {
	      sim<<">simulation "<<k<<endl;
	      DMM->simulation(alphabet_file,sim);
		  sim<<endl;
	    }
	  sim.close(); 
	  if(VERBOSE)
	    {
	      cout<<"Output file: "<< output_file <<".simulation.out"<<endl;
	    }
	}
      delete DMM;
    }
  return 0;
}        



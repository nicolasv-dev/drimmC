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
  //Markov file (fichier sorti par Greg)
  char * markov_file=NULL;
  //Config file (Pour une Polynomial)
  char * config_file=NULL;
  //order of the Markov model
  short order = -1;
  short g_order=-1;
  //degree of the polynom
  short degree = -1;
  short g_degree = -1;
  //Count words in the sequence
  int ct=-1;
  int cf=0;
  int over=0;
  int under=0;
  int Nobs=-1;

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
	    Nobs= atoi(argv[num_arg]); 	      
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
		  if (strcmp (argv[num_arg], "-m") == 0)
		    {
		      num_arg++ ;
		      markov_file= argv[num_arg] ;
		      num_arg++ ;
		    } 
		  else 
		    if (strcmp (argv[num_arg], "-over") == 0)
		      {
			num_arg++ ;
			over=1 ;
		      }  
		    else 
		      if (strcmp (argv[num_arg], "-under") == 0)
			{
			  num_arg++ ;
			  under=1 ;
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
			  {
			    cerr<<endl;
			    cerr<<"\x1b[001;031m#######################\x1b[000m"<<endl
				<<"\x1b[001;031m##### BAD OPTIONS #####\x1b[000m"<<endl
				<<"\x1b[001;031m#######################\x1b[000m"<<endl
				<<endl;
			    cerr << "Way to do : "<< argv[0]
				 << " -w <word>"
				 << " -c <Nobs>=0>"
				 << " -o <order>=0>"
				 << " -d <degree>=0>"
				 << " -a <alphabet_file>"
				 << " -s <sequence_file>"
				 << " -m <markov_file>"
				 << " -over"
				 << " -under"
				 << endl<<endl;
			    cerr << "Or : "<< argv[0]
				 << " -w <word>"
				 << " -c <Nobs>=0>"			       
				 << " -a <alphabet_file>"
				 << " -s <sequence_file>"
				 << " -m <markov_file>"
				 << " -over"
				 << " -under"
				 << " -cf <config_file>"
				 << endl<<endl;
			    return 1;
			  }
    }
 
  int error=0;
  if (word == NULL)
    {
      cerr<<"-w <words_file> ?"<<endl;
      error=1;
    }
  if (Nobs < 0)
    {
      cerr<<"-c <Nobs>=0> ?"<<endl;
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
  if (markov_file == NULL)
    {
      cerr<<"-m <markov_file> ? "<<endl;
      error=1;
    }
  if ( (over + under) == 0)
    {
      cerr<<"-over ? -under ?"<<endl;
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

  
  //++++++++++++++++++++
  //
  //  overrepresented
  //
  //++++++++++++++++++++


  if (over==1)
    {
   
      //==============================
      //Stochastiques, point par point
      //==============================
  
      Translator alpha(alphabet_file);
      
      if(cf==0)
	{
	  const SequenceSet seq(sequence_file, alphabet_file, order);
	  Polynomial DMM(seq(0), degree, false, false); 
 
	  //Ouverture du fichier de résultats      
	  ofstream fr1;
	  fr1.open("result.out");
	  if(VERBOSE)
	    {
	      cout<<endl;
	    }
	  DMM.printinfo(seq(0),fr1);
	  //Fermeture du fichier de résultats
	  fr1.close();

	  //ALGO DE GREG
 
	  int a,i,j,k,l,t;

	  /***************************************************/
	  /** Attention, faire pour plusieurs sequences...  **/
	  /***************************************************/
	  int sequence_size= seq.tell_length_seq(0);
	  //Taille de l'alphabet
	  int alphabet_size= alpha.tell_alphabet_size();

	  Word mot(word,alphabet_file);
	  cout<<word<<" "<<mot.expect(sequence_size,DMM)<<endl;
  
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
	  /*** Initialisation  ***/
	  /***********************/
	  //On récupère P et Q
	  ifstream PQ(markov_file);
	  char line[256];
	  int PQ_order, PQ_alphabet_size;
	  int * startcode = new int [nbst];	 
	  PQ.getline(line,256);
	  PQ.getline(line,256);
	  PQ>>PQ_alphabet_size>>PQ_order;
	  if ((PQ_order!= order)||(PQ_alphabet_size!= alphabet_size))
	    {
	      cout<<"Erreur... Incohérence taille alphabet ou ordre"<<endl;
	      return 1;  
	    }
	  PQ.getline(line,256); //Lit la fin de la ligne
	  PQ.getline(line,256);
	  for(i=0;i<nbst;i++)
	    {
	      PQ>>startcode[i];
	    }
	  PQ.getline(line,256);//Lit la fin de la ligne
	  int nfst;
	  PQ.getline(line,256);
	  PQ>>nfst;
	  PQ.getline(line,256);
	  PQ.getline(line,256);
 	  for(i=0;i<nfst;i++)
 	    {
 	      PQ.getline(line,256);
 	    }
	  PQ.getline(line,256);
	  int nstates, nz, Pnz, Qnz;
	  PQ>>nstates>>nz>>Pnz>>Qnz;
	  PQ.getline(line,256); //Lit la fin de la ligne
	  PQ.getline(line,256);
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
	      PQ>>fromP[i]>>toP[i]>>contentP[i];
	    }
	  PQ.getline(line,256); //Lit la fin de la ligne
	  PQ.getline(line,256);
	  for(i=0;i<Qnz;i++)
	    {
	      PQ>>fromQ[i]>>toQ[i]>>contentQ[i];
	    }
	  PQ.close();

	  if (Nobs == 0)
	    {
	      cout<<"over: Pvalue       = "<<1<<endl;
	      cout<<"over: -log(Pvalue) = "<<0<<endl;
	    }
	  else
	    {
	      //On initialise x, y, z, mu.
	      double ** v= new double* [Nobs];
	      v[0]= new double[Nobs*nstates];

	      double ** x= new double* [Nobs];
	      x[0]= new double[Nobs*nstates];

	      double ** y= new double* [Nobs];
	      y[0]= new double[Nobs*nstates];

	      double * z= new double[nstates];

	      for (i=1; i<Nobs; i++)
		{
		  v[i] = v[i-1]+ nstates;
		  x[i] = x[i-1]+ nstates;
		  y[i] = y[i-1]+ nstates;
		} 
	      for (i=0; i<Nobs; i++)
		{
		  for(j=0;j<nstates;j++)
		    {
		      v[i][j]=0;
		      x[i][j]=0;
		      y[i][j]=0;
		      z[j]=0;
		    }
		}

	      int n=sequence_size;
	      for(i=0; i<Qnz;i++)
		{
		  x[0][fromQ[i]]+=DMM.Pi(n-3,contentQ[i]);
		  v[0][fromQ[i]]+=DMM.Pi(n-3,contentQ[i]); 
		}

  	      /*****************************/
  	      /*** La Boucle principale  ***/
  	      /*****************************/
  	      
  	      for(t=0;t<n-2;t++)
  		{
		  //Stockage des Pi qqc...
		  int tstoc=Pnz+Qnz;
		  double * Pi_stoc= new double [tstoc];
		  for(j=0;j<Pnz;j++)
		    {
		      Pi_stoc[j]=DMM.Pi(n-3-t,contentP[j]);
		    }
		  for(j=Pnz;j<tstoc;j++)
		    {
		      Pi_stoc[j]=DMM.Pi(n-3-t,contentQ[j-Pnz]);
		    }



  		  for(j=0;j<Nobs;j++)
  		    {
  		      for(k=0;k<nstates;k++)
  			{
  			  y[j][k]=x[j][k];
  			}
  		    }
  		  //Remise à zéro des x[i] pour la multiplication matricielle
  		  for(j=0;j<Nobs;j++)
  		    {
  		      for(k=0;k<nstates;k++)
  			{
  			  x[j][k]=0;
  			}
  		    }
  		  for(j=0;j<Pnz;j++)
  		    {
  		      //x[0][fromP[j]]+=DMM.Pi(n-3-t,contentP[j])*y[0][toP[j]];
		      x[0][fromP[j]]+=Pi_stoc[j]*y[0][toP[j]];
  		    } 
  		  for(i=1;i<Nobs;i++)
  		    {
  		      for(j=0;j<Pnz;j++)
  			{
  			  //x[i][fromP[j]]+=DMM.Pi(n-3-t,contentP[j])*y[i][toP[j]]; 
			  x[i][fromP[j]]+=Pi_stoc[j]*y[i][toP[j]]; 
  			}
  		      for(j=0;j<Qnz;j++)
  			{
  			  //x[i][fromQ[j]]+=DMM.Pi(n-3-t,contentQ[j])*y[i-1][toQ[j]];
			  x[i][fromQ[j]]+=Pi_stoc[Pnz+j]*y[i-1][toQ[j]];
  			}
  		    }
  		  for(j=0;j<Nobs;j++)
  		    {
  		      for(k=0;k<nstates;k++)
  			{
  			  x[j][k]+=v[j][k];
  			}
  		    }
		  delete[] Pi_stoc;
  		}

  	      for(j=0;j<nstates;j++)
  		{
  		  z[j]=x[Nobs-1][j];
  		}

	      double pvalue=0;
	      double * mu= new double[nbst];

 	      //Lois stationnaire de Pi_0
 	      if(order==0)
 		{
 		  int i;
 		  for (i=0;i<nbst;i++)
 		    {
 		      mu[i]=DMM.Pi(0,0,i);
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
 			  Pi_t(j+nbc*i)=DMM.Pi(0,i,j);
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
	      cout<<"over: Pvalue       = "<<pvalue<<endl;
	      cout<<"over: -log(Pvalue) = "<<-log(pvalue)/log(10)<<endl;

	      delete[] v[0];
	      delete[] x[0];
	      delete[] y[0];
	      delete[] v;
	      delete[] x;
	      delete[] y;
	      delete[] z;	    
	      delete[] mu;
	    }
	  delete[] dataP;
	  delete[] dataQ;	 
	  delete[] startcode; 
	}

      /*************************************/
      /*************************************/
      /*************************************/
      /*************************************/
      /***                               ***/
      /***        Fichier config         ***/
      /***                               ***/
      /*************************************/
      /*************************************/
      /*************************************/
      /*************************************/
  
      else
	{
	  Polynomial DMM(config_file); 
	  order=DMM.order();
	  //Ouverture du fichier de résultats      
	  ofstream fr1;
	  fr1.open("result.out");
	  if(VERBOSE)
	    {
	      cout<<endl;
	    }
	  DMM.printinfo(alpha,fr1);
	  //Fermeture du fichier de résultats
	  fr1.close();

	  //ALGO DE GREG
 
	  int a,i,j,k,l,t;

	  /***************************************************/
	  /** Attention, faire pour plusieurs sequences...  **/
	  /***************************************************/
	  int sequence_size= DMM.length();
	  //Taille de l'alphabet
	  int alphabet_size= alpha.tell_alphabet_size();
	  
	  Word mot(word,alphabet_file);
	  cout<<word<<" "<<mot.expect(sequence_size,DMM)<<endl;
  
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
	  /*** Initialisation  ***/
	  /***********************/
	  //On récupère P et Q
	  ifstream PQ(markov_file);
	  char line[256];
	  int PQ_order, PQ_alphabet_size;
	  int * startcode = new int [nbst];	 
	  PQ.getline(line,256);
	  PQ.getline(line,256);
	  PQ>>PQ_alphabet_size>>PQ_order;
	  if ((PQ_order!= order)||(PQ_alphabet_size!= alphabet_size))
	    {
	      cout<<"Erreur... Incohérence taille alphabet ou ordre"<<endl;
	      return 1;  
	    }
	  PQ.getline(line,256); //Lit la fin de la ligne
	  PQ.getline(line,256);
	  for(i=0;i<nbst;i++)
	    {
	      PQ>>startcode[i];
	    }
	  PQ.getline(line,256);//Lit la fin de la ligne
	  int nfst;
	  PQ.getline(line,256);
	  PQ>>nfst;
	  PQ.getline(line,256);
	  PQ.getline(line,256);
 	  for(i=0;i<nfst;i++)
 	    {
 	      PQ.getline(line,256);
 	    }
	  PQ.getline(line,256);
	  int nstates, nz, Pnz, Qnz;
	  PQ>>nstates>>nz>>Pnz>>Qnz;
	  PQ.getline(line,256); //Lit la fin de la ligne
	  PQ.getline(line,256);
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
	      PQ>>fromP[i]>>toP[i]>>contentP[i];
	    }
	  PQ.getline(line,256); //Lit la fin de la ligne
	  PQ.getline(line,256);
	  for(i=0;i<Qnz;i++)
	    {
	      PQ>>fromQ[i]>>toQ[i]>>contentQ[i];
	    }
	  PQ.close();

	  if (Nobs == 0)
	    {
	      cout<<"over: Pvalue       = "<<1<<endl;
	      cout<<"over: -log(Pvalue) = "<<0<<endl;
	    }
	  else
	    {
	      //On initialise x, y, z, mu.
	      double ** v= new double* [Nobs];
	      v[0]= new double[Nobs*nstates];

	      double ** x= new double* [Nobs];
	      x[0]= new double[Nobs*nstates];

	      double ** y= new double* [Nobs];
	      y[0]= new double[Nobs*nstates];

	      double * z= new double[nstates];

	      for (i=1; i<Nobs; i++)
		{
		  v[i] = v[i-1]+ nstates;
		  x[i] = x[i-1]+ nstates;
		  y[i] = y[i-1]+ nstates;
		} 
	      for (i=0; i<Nobs; i++)
		{
		  for(j=0;j<nstates;j++)
		    {
		      v[i][j]=0;
		      x[i][j]=0;
		      y[i][j]=0;
		      z[j]=0;
		    }
		}
	      
	      int n=sequence_size;
	      for(i=0; i<Qnz;i++)
		{
		  x[0][fromQ[i]]+=DMM.Pi(n-3,contentQ[i]);  
		  v[0][fromQ[i]]+=DMM.Pi(n-3,contentQ[i]);
		}

 	      /*****************************/
 	      /*** La Boucle principale  ***/
 	      /*****************************/
 	      
 	      for(t=0;t<n-2;t++)
 		{
		  //Stockage des Pi qqc...
		  int tstoc=Pnz+Qnz;
		  double * Pi_stoc= new double [tstoc];
		  for(j=0;j<Pnz;j++)
		    {
		      Pi_stoc[j]=DMM.Pi(n-3-t,contentP[j]);
		    }
		  for(j=Pnz;j<tstoc;j++)
		    {
		      Pi_stoc[j]=DMM.Pi(n-3-t,contentQ[j-Pnz]);
		    }
		
 		  for(j=0;j<Nobs;j++)
 		    {
 		      for(k=0;k<nstates;k++)
 			{
 			  y[j][k]=x[j][k];
 			}
 		    }
 		  //Remise à zéro des x[i] pour la multiplication matricielle
 		  for(j=0;j<Nobs;j++)
 		    {
 		      for(k=0;k<nstates;k++)
 			{
 			  x[j][k]=0;
 			}
 		    }
 		  for(j=0;j<Pnz;j++)
 		    {
 		      //x[0][fromP[j]]+=DMM.Pi(n-3-t,contentP[j])*y[0][toP[j]];
		      x[0][fromP[j]]+=Pi_stoc[j]*y[0][toP[j]];		      
 		    } 
 		  for(i=1;i<Nobs;i++)
 		    {
 		      for(j=0;j<Pnz;j++)
 			{
 			  //x[i][fromP[j]]+=DMM.Pi(n-3-t,contentP[j])*y[i][toP[j]]; 
			  x[i][fromP[j]]+=Pi_stoc[j]*y[i][toP[j]]; 
			}
 		      for(j=0;j<Qnz;j++)
 			{
 			  //x[i][fromQ[j]]+=DMM.Pi(n-3-t,contentQ[j])*y[i-1][toQ[j]];
			  x[i][fromQ[j]]+=Pi_stoc[Pnz+j]*y[i-1][toQ[j]];
			}
 		    }
 		  for(j=0;j<Nobs;j++)
 		    {
 		      for(k=0;k<nstates;k++)
 			{
 			  x[j][k]+=v[j][k];
			}
		    }
		  delete[] Pi_stoc;
		}

 	      for(j=0;j<nstates;j++)
 		{
 		  z[j]=x[Nobs-1][j];
 		}


	      double pvalue=0;
	      double * mu= new double[nbst];

	      //Lois stationnaire de Pi_0
	      if(order==0)
		{
		  int i;
		  for (i=0;i<nbst;i++)
		    {
		      mu[i]=DMM.Pi(0,0,i);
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
			  Pi_t(j+nbc*i)=DMM.Pi(0,i,j);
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
	      cout<<"over: Pvalue       = "<<pvalue<<endl;
	      cout<<"over: -log(Pvalue) = "<< -log(pvalue)/log(10)<<endl;

	      delete[] v[0];
	      delete[] x[0];
	      delete[] y[0];
	      delete[] v;
	      delete[] x;
	      delete[] y;
	      delete[] z;
	      delete[] mu;
	    }
	  delete[] startcode; 
	  delete[] dataP;
	  delete[] dataQ;
	}
    }


  //++++++++++++++++++++
  //
  //  underrepresented
  //
  //++++++++++++++++++++


  if (under==1)
    {

      //==============================
      //Stochastiques, point par point
      //==============================
  
      Translator alpha(alphabet_file);
     
      if(cf==0)
	{
	  const SequenceSet seq(sequence_file, alphabet_file, order);
	  Polynomial DMM(seq(0), degree, false, false); 
 
	  //Ouverture du fichier de résultats      
	  ofstream fr1;
	  fr1.open("result.out");
	  if(VERBOSE)
	    {
	      cout<<endl;
	    }
	  DMM.printinfo(seq(0),fr1);
	  //Fermeture du fichier de résultats
	  fr1.close();

	  //ALGO DE GREG
 
	  int a,i,j,k,l,t;

	  /***************************************************/
	  /** Attention, faire pour plusieurs sequences...  **/
	  /***************************************************/
	  int sequence_size= seq.tell_length_seq(0);
	  //Taille de l'alphabet
	  int alphabet_size= alpha.tell_alphabet_size();
	  	  
	  Word mot(word,alphabet_file);
	  cout<<word<<" "<<mot.expect(sequence_size,DMM)<<endl;
  
	  //Number of starting states//Number of starting states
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
	  /*** Initialisation  ***/
	  /***********************/
	  //On récupère P et Q
	  ifstream PQ(markov_file);
	  char line[256];
	  int PQ_order, PQ_alphabet_size;
	  int * startcode = new int [nbst];	 
	  PQ.getline(line,256);
	  PQ.getline(line,256);
	  PQ>>PQ_alphabet_size>>PQ_order;
	  if ((PQ_order!= order)||(PQ_alphabet_size!= alphabet_size))
	    {
	      cout<<"Erreur... Incohérence taille alphabet ou ordre"<<endl;
	      return 1;  
	    }
	  PQ.getline(line,256); //Lit la fin de la ligne
	  PQ.getline(line,256);
	  for(i=0;i<nbst;i++)
	    {
	      PQ>>startcode[i];
	    }
	  PQ.getline(line,256);//Lit la fin de la ligne
	  int nfst;
	  PQ.getline(line,256);
	  PQ>>nfst;
	  PQ.getline(line,256);
	  PQ.getline(line,256);
 	  for(i=0;i<nfst;i++)
 	    {
 	      PQ.getline(line,256);
 	    }
	  PQ.getline(line,256);
	  int nstates, nz, Pnz, Qnz;
	  PQ>>nstates>>nz>>Pnz>>Qnz;
	  PQ.getline(line,256); //Lit la fin de la ligne
	  PQ.getline(line,256);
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
	      PQ>>fromP[i]>>toP[i]>>contentP[i];
	    }
	  PQ.getline(line,256); //Lit la fin de la ligne
	  PQ.getline(line,256);
	  for(i=0;i<Qnz;i++)
	    {
	      PQ>>fromQ[i]>>toQ[i]>>contentQ[i];
	    }
	  PQ.close();

	  //On initialise x, y, mu.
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

	  /*****************************/
	  /*** La Boucle principale  ***/
	  /*****************************/
	  int n=sequence_size;
	  for(t=0;t<n-1;t++)
	    {	 
	      //Stockage des Pi qqc...
	      int tstoc=Pnz+Qnz;
	      double * Pi_stoc= new double [tstoc];
	      for(j=0;j<Pnz;j++)
		{
		  Pi_stoc[j]=DMM.Pi(n-2-t,contentP[j]);
		}
	      for(j=Pnz;j<tstoc;j++)
		{
		  Pi_stoc[j]=DMM.Pi(n-2-t,contentQ[j-Pnz]);
		}

	      for(j=0;j<Nobs+1;j++)
		{
		  for(k=0;k<nstates;k++)
		    {
		      y[j][k]=x[j][k];
		    }
		}
	      //Remise à zéro des x[i] pour la multiplication matricielle
	      for(j=0;j<Nobs+1;j++)
		{
		  for(k=0;k<nstates;k++)
		    {
		      x[j][k]=0;
		    }
		}
	      for(j=0;j<Pnz;j++)
		{
		  //x[0][fromP[j]]+=DMM.Pi(n-2-t,contentP[j])*y[0][toP[j]];
		  x[0][fromP[j]]+=Pi_stoc[j]*y[0][toP[j]];
		}
	      for(i=1;i<Nobs+1;i++)
		{
		  for(j=0;j<Pnz;j++)
		    {
		      //x[i][fromP[j]]+=DMM.Pi(n-2-t,contentP[j])*y[i][toP[j]];
		      x[i][fromP[j]]+=Pi_stoc[j]*y[i][toP[j]];
		    }
		  for(j=0;j<Qnz;j++)
		    {
		      //x[i][fromQ[j]]+=DMM.Pi(n-2-t,contentQ[j])*y[i-1][toQ[j]];
		      x[i][fromQ[j]]+=Pi_stoc[Pnz+j]*y[i-1][toQ[j]];
		    }
		}
	      delete[] Pi_stoc;
	    }

	  double pvalue=0;
	  double * mu= new double[nbst];

	  //Lois stationnaire de Pi_0
	  if(order==0)
	    {
	      int i;
	      for (i=0;i<nbst;i++)
		{
		  mu[i]=DMM.Pi(0,0,i);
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
		      Pi_t(j+nbc*i)=DMM.Pi(0,i,j);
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
	      //mu[i]=1.0/double(nbst);
	      pvalue+=mu[i]*x[Nobs][startcode[i]];
	    }   
	  cout<<"under: Pvalue      = "<<pvalue<<endl;
	  cout<<"under: log(Pvalue) = "<<log(pvalue)/log(10)<<endl;

	  delete[] dataP;
	  delete[] dataQ;
	  delete[] x[0];
	  delete[] y[0];
	  delete[] x;
	  delete[] y;
	  delete[] mu; 
	  delete[] startcode;
	}

      /*************************************/
      /*************************************/
      /*************************************/
      /*************************************/
      /***                               ***/
      /***        Fichier config         ***/
      /***                               ***/
      /*************************************/
      /*************************************/
      /*************************************/
      /*************************************/
  
      else
	{
	  Polynomial DMM(config_file); 
	  order=DMM.order();
	  //Ouverture du fichier de résultats      
	  ofstream fr1;
	  fr1.open("result.out");
	  if(VERBOSE)
	    {
	      cout<<endl;
	    }
	  DMM.printinfo(alpha,fr1);
	  //Fermeture du fichier de résultats
	  fr1.close();

	  //ALGO DE GREG
 
	  int a,i,j,k,l,t;

	  /***************************************************/
	  /** Attention, faire pour plusieurs sequences...  **/
	  /***************************************************/
	  int sequence_size= DMM.length();
	  //Taille de l'alphabet
	  int alphabet_size= alpha.tell_alphabet_size();
	  	  
	  Word mot(word,alphabet_file);
	  cout<<word<<" "<<mot.expect(sequence_size,DMM)<<endl;
  
	  //Number of starting states//Number of starting states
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
	  /*** Initialisation  ***/
	  /***********************/
	  //On récupère P et Q
	   ifstream PQ(markov_file);
	  char line[256];
	  int PQ_order, PQ_alphabet_size;
	  int * startcode = new int [nbst];	 
	  PQ.getline(line,256);
	  PQ.getline(line,256);
	  PQ>>PQ_alphabet_size>>PQ_order;
	  if ((PQ_order!= order)||(PQ_alphabet_size!= alphabet_size))
	    {
	      cout<<"Erreur... Incohérence taille alphabet ou ordre"<<endl;
	      return 1;  
	    }
	  PQ.getline(line,256); //Lit la fin de la ligne
	  PQ.getline(line,256);
	  for(i=0;i<nbst;i++)
	    {
	      PQ>>startcode[i];
	    }
	  PQ.getline(line,256);//Lit la fin de la ligne
	  int nfst;
	  PQ.getline(line,256);
	  PQ>>nfst;
	  PQ.getline(line,256);
	  PQ.getline(line,256);
 	  for(i=0;i<nfst;i++)
 	    {
 	      PQ.getline(line,256);
 	    }
	  PQ.getline(line,256);
	  int nstates, nz, Pnz, Qnz;
	  PQ>>nstates>>nz>>Pnz>>Qnz;
	  PQ.getline(line,256); //Lit la fin de la ligne
	  PQ.getline(line,256);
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
	      PQ>>fromP[i]>>toP[i]>>contentP[i];
	    }
	  PQ.getline(line,256); //Lit la fin de la ligne
	  PQ.getline(line,256);
	  for(i=0;i<Qnz;i++)
	    {
	      PQ>>fromQ[i]>>toQ[i]>>contentQ[i];
	    }
	  PQ.close();

	  //On initialise x, y, z, mu.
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

	  /*****************************/
	  /*** La Boucle principale  ***/
	  /*****************************/
	  int n=sequence_size;
	  for(t=0;t<n-1;t++)
	    {	 
	      //Stockage des Pi qqc...
	      int tstoc=Pnz+Qnz;
	      double * Pi_stoc= new double [tstoc];
	      for(j=0;j<Pnz;j++)
		{
		  Pi_stoc[j]=DMM.Pi(n-2-t,contentP[j]);
		}
	      for(j=Pnz;j<tstoc;j++)
		{
		  Pi_stoc[j]=DMM.Pi(n-2-t,contentQ[j-Pnz]);
		}
	      
	      for(j=0;j<Nobs+1;j++)
		{
		  for(k=0;k<nstates;k++)
		    {
		      y[j][k]=x[j][k];
		    }
		}
	      //Remise à zéro des x[i] pour la multiplication matricielle
	      for(j=0;j<Nobs+1;j++)
		{
		  for(k=0;k<nstates;k++)
		    {
		      x[j][k]=0;
		    }
		}
	      for(j=0;j<Pnz;j++)
		{
		  //x[0][fromP[j]]+=DMM.Pi(n-2-t,contentP[j])*y[0][toP[j]];
		  x[0][fromP[j]]+=Pi_stoc[j]*y[0][toP[j]];
		}
	      for(i=1;i<Nobs+1;i++)
		{
		  for(j=0;j<Pnz;j++)
		    {
		      //x[i][fromP[j]]+=DMM.Pi(n-2-t,contentP[j])*y[i][toP[j]];
		      x[i][fromP[j]]+=Pi_stoc[j]*y[i][toP[j]];
		    }
		  for(j=0;j<Qnz;j++)
		    {
		      //x[i][fromQ[j]]+=DMM.Pi(n-2-t,contentQ[j])*y[i-1][toQ[j]];
		      x[i][fromQ[j]]+=Pi_stoc[Pnz+j]*y[i-1][toQ[j]];
		    }
		}
	      delete[] Pi_stoc;
	    }

	  double pvalue=0;
	  double * mu= new double[nbst];


	  //Lois stationnaire de Pi_0
	  if(order==0)
	    {
	      int i;
	      for (i=0;i<nbst;i++)
		{
		  mu[i]=DMM.Pi(0,0,i);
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
		      Pi_t(j+nbc*i)=DMM.Pi(0,i,j);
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
	  cout<<"under: Pvalue      = "<<pvalue<<endl;
	  cout<<"under: log(Pvalue) = "<<log(pvalue)/log(10)<<endl;
	      
	  delete[] dataP;
	  delete[] dataQ;
	  delete[] x[0];
	  delete[] y[0];
	  delete[] x;
	  delete[] y;	     
	  delete[] mu;
	  delete[] startcode;
	}
    }
  return 0;
}        

  

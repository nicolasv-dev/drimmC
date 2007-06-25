#include "Drifting_Markov.h"

//===================================================================================
//===================================================================================

//////////////////
// CONSTRUCTORS //
//////////////////

//###################################################################################

Drifting_Markov::Drifting_Markov(const Sequence & seq)
{
  //Initialization of private members
  _order= seq.tell_order();
  _alphabet_size = seq.tell_alphabet_size(); 
  _tPi=_alphabet_size * int(pow(double(_alphabet_size),_order));
  _n = seq.tell_length();
}

//###################################################################################

//Mean Pi_t

Drifting_Markov::Drifting_Markov(const SequenceSet & seqset)
{
  //Initialization of private members
  _order= seqset(0).tell_order();
  _alphabet_size = seqset(0).tell_alphabet_size(); 
  _tPi=_alphabet_size * int(pow(double(_alphabet_size),_order));
  _n = seqset(0).tell_length();
}

//###################################################################################

Drifting_Markov::Drifting_Markov()
{
}

//###################################################################################

Drifting_Markov::Drifting_Markov(Drifting_Markov & C)
{
  _alphabet_size = C._alphabet_size;
  _tPi = C._tPi;
  _order = C._order;
  _n=C._n;
}


//===========================================================================================
//===========================================================================================

////////////////
// DESTRUCTOR //
////////////////

//###########################################################################################

Drifting_Markov::~Drifting_Markov(){}

//###########################################################################################

//Log_likelihood
double Drifting_Markov::log_likelihood(const Sequence & seq)
{
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  int i,j;
  unsigned long t; 
  double L=0; 
  int mot;
  int code;
  if(_order==0)
    {
      for(t=_order;t<_n;t++)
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
	  double plus=log(Pi_t.Mu(code-ud));
	  L=L+ plus;
	}

      //Rest of the sequence
      for(t=_order;t<_n;t++)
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
  return L;
}

//###########################################################################################

//AIC
double Drifting_Markov::AIC(const Sequence & seq)
{
  double AIC;
  double L=log_likelihood(seq);
  AIC=2*L-2*nb_param();

  return AIC;
}

//###########################################################################################

//BIC
double Drifting_Markov::BIC(const Sequence & seq)
{
  double BIC;
  double L=log_likelihood(seq);
  BIC=2*L-nb_param()*log(double(_n));

  return BIC;
}


//###########################################################################################

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//          Not beautiful!    Not useful!
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

double Drifting_Markov::JNSQ_DMM(const Sequence & seq)
{
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  int i,j;
  unsigned long t; 
  double L=0; 
  int mot;
  int code;

  if(_order==0)
    {
      for(t=_order;t<_n;t++)
	{
	  code=seq.tell_code(t);
	  if(code<0)
	    //PROBLEME DES LETTRES INVALIDES 
	    //ex : aappaa à l'ordre 2 fera 0.25*Pi(0)*0.25^4 au lieu de 0.25*Pi(0)*0.25^3*Pi(0)
	    {
	      L=L+(_order+1)* pow(1-1.0/double(nbc),2);
	      t=t+_order;
	    }
	  else
	    {
	      mot=code; 
	      L=L+pow(1-Pi(t,mot),2); 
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
	  L=L+ (1-plus)*(1-plus);
	}
      else
	{
	  double plus=log(Pi_t.Mu(code-ud));
	  L=L+ (1-plus)*(1-plus);
	}

      //Rest of the sequence
      for(t=_order;t<_n;t++)
	{
	  code=seq.tell_code(t);
	  if(code-uf<0)
	    //PROBLEME DES LETTRES INVALIDES 
	    //ex : aappaa à l'ordre 2 fera 0.25*Pi(0)*0.25^4 au lieu de 0.25*Pi(0)*0.25^3*Pi(0)
	    {
	      L=L+(_order+1)* pow(1-1.0/double(nbc),2);
	      t=t+_order;
	    }
	  else
	    {
	      mot=code-uf; 	      
	      L=L+pow(1-Pi(t,mot),2); 	
	    }
	}
    }
  return L;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

double Drifting_Markov::JNSQ_MM(const Sequence & seq)
{ 
  int nbc=_alphabet_size;  
  int nbl= int(pow(double(_alphabet_size),_order));
  int i,j;
  unsigned long t; 
  double L=0; 
  int mot;
  int code;


  //Classical Markov model
  double ** Pi_h;
  Pi_h= new double * [nbl];
  Pi_h[0]= new double[nbl*nbc];
  for(i=1;i<nbl;i++)
   {
     Pi_h[i]=Pi_h[i-1]+nbc;
   }
  
  Markov  M(seq);
  M.compute_stat_law(true);
  const double * Pi=M.markov_matrix();
  for (i=0;i<nbl;i++)  
    {
      for (j=0; j<nbc; j++)
	{
	  Pi_h[i][j]=Pi[j+nbc*i];
	}
    }

  if(_order==0)
    {
      //Rest of the sequence
      for(t=_order;t<_n;t++)
	{
	  code=seq.tell_code(t);
	  if(code<0)
	    //PROBLEME DES LETTRES INVALIDES ex : aappaa à l'ordre 2 fera 0.25*Pi(0)*0.25^4
	    //au lieu de 0.25*Pi(0)*0.25^3*Pi(0)
	    {
	      L=L+(_order+1)* pow(1-1.0/double(nbc),2);
	      t=t+_order;
	    }
	  else
	    {
	      mot=code; 	  	  
	      L=L+pow(1-Pi_h[mot/4][mot%4],2); 	  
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
      if(code-ud<0)
	{
	  //PROBLEME DES LETTRES INVALIDES
	  double plus= log(pow(1.0/double(nbc), double(_order)));
	  L=L+ (1-plus)*(1-plus);
	}
      else
	{
	  double plus=log(M.Mu(code-ud));
	  L=L+ (1-plus)*(1-plus);
	}

      //Rest of the sequence
      for(t=_order;t<_n;t++)
	{
	  code=seq.tell_code(t);
	  if(code-uf<0)
	    //PROBLEME DES LETTRES INVALIDES ex : aappaa à l'ordre 2 fera 0.25*Pi(0)*0.25^4
	    //au lieu de 0.25*Pi(0)*0.25^3*Pi(0)
	    {
	      L=L+(_order+1)* pow(1-1.0/double(nbc),2);
	      t=t+_order;
	    }
	  else
	    {
	      mot=code-uf; 	  	  
	      L=L+pow(1-Pi_h[mot/4][mot%4],2); 	  
	    }
	}
    }
  return L;
}

//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

//Warning:  same order than Drifting_Markov
double Drifting_Markov::JNSQ_HMM(const Sequence & seq, char * model, char * viter, int order, int etats)
{  
  int nbc=_alphabet_size; 
  int nbl= int(pow(double(_alphabet_size),order));
  int i,j,k,nbe;
  ifstream mod(model);
  ifstream vit(viter);  
  double **** M = new double *** [etats];
  for(nbe=0;nbe<etats;nbe++)
    {
      M[nbe] = new double ** [order+1];
      for(i=0; i<order+1; i++)
	{ 
	  int nbl=int(pow(double(nbc),double(i)));    
	  M[nbe][i]= new double * [nbl];
	  M[nbe][i][0]= new double [nbc*nbl];
	  for(j=1;j<nbl;j++)
	    {
	      M[nbe][i][j] = M[nbe][i][j-1]+ nbc;
	    }
	}
    }
  for(nbe=0;nbe<etats;nbe++)
    { 
      char line[256];
      char truc[256];
      mod>>truc;
      while (!compare(truc,"BEGIN_OBSERVATIONS"))
 	{
 	  mod.getline(line,256);	
 	  mod>>truc;
 	}
      mod.getline(line,256);
      mod.getline(line,256);
      mod.getline(line,256);
      mod.getline(line,256); 
      mod.getline(line,256);
      mod.getline(line,256);
      for(i=0;i<order+1;i++)
	{
	  int nbl=int(pow(double(nbc),double(i)));
	  for(j=0;j<nbl;j++)
	    {
	      for(k=0;k<nbc;k++)
		{
		  mod>>M[nbe][i][j][k];
		}	     
	    }
	} 
    }
 
  
  char line[256];
  int etat, etat_p;
  vit.getline(line,256);
  vit.getline(line,256);
  etat_p=-1;
  double L=1;
  int mot;
  int code;
  int t;

  if(_order==0)
    {
      t=0;
      //Rest of the sequence
      while(t<_n)
	{ 
	  vit>>etat;
	  code=seq.tell_code(t);
	  if(code<0)
	    //PROBLEME DES LETTRES INVALIDES ex : aappaa à l'ordre 2 fera 0.25*Pi(0)*0.25^4
	    //au lieu de 0.25*Pi(0)*0.25^3*Pi(0)
	    {
	      L=L+(order+1)* pow(1-1.0/double(nbc),2);
	      for(i=1;i<order;i++)
		{
		  vit>>etat;
		}
	      t=t+order;
	    }
	  else
	    {
	      mot=code; 	      
	      L=L+pow(1-M[etat][order][mot/4][mot%4],2); 	 	
	      t++;  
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
      for(i=1;i<order;i++)
	{
	  ud+=int(pow(double(_alphabet_size),i));
	}
  
      t=0;
      vit>>etat;
      //first order letters with stationary laws
      code=seq.tell_code(t+order-1);
      if(code-ud<0)
	{
	  //PROBLEME DES LETTRES INVALIDES
	  double plus= log(pow(1.0/double(nbc), double(order)));
	  L=L+ (1-plus)*(1-plus);
	}
      else
	{
	  double plus=log(M[etat][order-1][0][code-ud]);
	  L=L+ (1-plus)*(1-plus);
	}
      //Run...
      for(i=1;i<order;i++)
	{
	  vit>>etat;
	}
      t=t+order;
   
	 
      //Rest of the sequence
      while(t<_n)
	{ 
	  vit>>etat;
	  code=seq.tell_code(t);
	  if(code-uf<0)
	    //PROBLEME DES LETTRES INVALIDES ex : aappaa à l'ordre 2 fera 0.25*Pi(0)*0.25^4
	    //au lieu de 0.25*Pi(0)*0.25^3*Pi(0)
	    {
	      L=L+(order+1)* pow(1-1.0/double(nbc),2);
	      for(i=1;i<order;i++)
		{
		  vit>>etat;
		}
	      t=t+order;
	    }
	  else
	    {
	      mot=code-uf; 	      
	      L=L+pow(1-M[etat][order][mot/4][mot%4],2); 	 	
	      t++;  
	    }
	}
    }   

  mod.close();
  vit.close();
   
   
  int c;
  for(nbe=0;nbe<etats;nbe++)
    {
      for (c=0;c<order+1;c++)
	{
	  delete[] M[nbe][c][0];
	  delete[] M[nbe][c];    
	}
      delete[] M[nbe];
    }
  delete[] M; 
  return L;   
}


//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//                   End of Not Beautiful!
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
//+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

//===========================================================================================
//===========================================================================================

int Drifting_Markov::proba_stat_evol(int num)
{
  if(VERBOSE)
    {
      cout<<"Evolution of stationary laws..."<<endl;
    }

  if(_order==0)
    {
      int i,j;
      unsigned long t;
      //For the too long sequence
      int pas= _n/10000 +1; //"+1" for sequence size smaller than 10000
      int nbc=_alphabet_size;
      int nbl= int(pow(double(_alphabet_size),_order));
 
      stringstream trace_file;
      trace_file<<"trace_stat_"<<num<<".out";

      ofstream tr;
      tr.open(trace_file.str().c_str());

      for(t=0;t<_n;t=t+pas)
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
      cout<<"Output file: "<<"trace_stat_"<<num<<".out"<<endl;
    }
  else
    {
      int i,j;
      unsigned long t;
      //For the too long sequence
      int pas= _n/10000 +1; //"+1" for sequence size smaller than 10000
      int nbc=_alphabet_size;
      int nbl= int(pow(double(_alphabet_size),_order));
      Markov Pi_t(_alphabet_size,_order);
  
  

      stringstream trace_file;
      trace_file<<"trace_stat_"<<num<<".out";

      ofstream tr;
      tr.open(trace_file.str().c_str());

      for(t=0;t<_n;t=t+pas)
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
      cout<<"Output file: "<<"trace_stat_"<<num<<".out"<<endl;
    }
  return 0;
}

//===========================================================================================
//===========================================================================================

double Drifting_Markov::proba_stat(unsigned long t, int letter)
{
  if ((letter<0)||(letter>_alphabet_size-1))
    {
      cout<<"Error proba_stat: letter not correct"<<endl;
      return 0;
    }

  double result=0;
  if(_order==0)
    {
      int i,j;
      int nbc=_alphabet_size;
      int nbl= int(pow(double(_alphabet_size),_order));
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

//===========================================================================================
//===========================================================================================

int Drifting_Markov::proba_stat_evol(int num, unsigned long in, unsigned long out)
{
  if(VERBOSE)
    {
      cout<<"Evolution of stationary laws..."<<endl;
    }
  if(_order==0)
    {
      int i,j;
      unsigned long t;
      unsigned long n=out-in;
      //For the too long sequence
      int pas= _n/10000 +1; //"+1" for sequence size smaller than 10000
      int nbc=_alphabet_size;
      int nbl= int(pow(double(_alphabet_size),_order));
 


      stringstream trace_file;
      trace_file<<"trace_stat_segment_"<<num<<".out";

      ofstream tr;
      tr.open(trace_file.str().c_str());

      for(t=in;t<out;t=t+pas)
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
       cout<<"Output file: "<<"trace_stat_segment_"<<num<<".out"<<endl;
    }
  else
    {
      int i,j;
      unsigned long t;
      unsigned long n=out-in;
      //For the too long sequence
      int pas= _n/10000 +1; //"+1" for sequence size smaller than 10000
      int nbc=_alphabet_size;
      int nbl= int(pow(double(_alphabet_size),_order));
      Markov Pi_t(_alphabet_size,_order);
  
      stringstream trace_file;
      trace_file<<"trace_stat_segment_"<<num<<".out";

      ofstream tr;
      tr.open(trace_file.str().c_str());

      for(t=in;t<out;t=t+pas)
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
      cout<<"Output file: "<<"trace_stat_segment_"<<num<<".out"<<endl;
    }
  return 0;
}

//###########################################################################################


//===========================================================================================
//===========================================================================================

int Drifting_Markov::distrib_evol(int num)
{
  if(VERBOSE)
    {
      cout<<"Evolution of distributions..."<<endl;
    }

  if(_order==0)
    {
      int i,j;
      unsigned long t;
      //For the too long sequence
      int pas= _n/10000 +1; //"+1" for sequence size smaller than 10000
      int nbc=_alphabet_size;
      int nbl= int(pow(double(_alphabet_size),_order));
 
      stringstream trace_file;
      trace_file<<"trace_dist_"<<num<<".out";

      ofstream tr;
      tr.open(trace_file.str().c_str());

      for(t=0;t<_n;t=t+pas)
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
      cout<<"Output file: "<<"trace_dist_"<<num<<".out"<<endl;
    }
  else
    {
      int i,j;
      unsigned long t;
      //For the too long sequence
      int pas= _n/10000 +1; //"+1" for sequence size smaller than 10000
      int nbc=_alphabet_size;
      int nbl= int(pow(double(_alphabet_size),_order));
      Markov Pi_t(_alphabet_size,_order);
  
      stringstream trace_file;
      trace_file<<"trace_dist_"<<num<<".out";

      ofstream tr;
      tr.open(trace_file.str().c_str());

      //First distribution
      for(i=0;i<nbl;i++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      Pi_t(j+nbc*i)=Pi(0,i,j);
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

      double * dist= new double[_alphabet_size];
      for (i=0;i<_alphabet_size;i++)
	{
	  dist[i]=law[i];
	}

      //Print trace file 
      tr<<"0"<<" ";
      for(j=0;j<nbc;j++)
	{
	  tr<<law[j]<<" ";
	}
      tr<<endl;
   
      //Distributions
      for(t=1;t<_n;t++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      law[j]=0;
	      for(i=0;i<nbl;i++)
		{
		  law[j]+=dist[i]*Pi(t,i,j);
		}
	      dist[j]=law[j];
	    }

	  //Print trace file 
	  if((t%pas)==0)
	    {
	      tr<<t<<" ";
	      for(j=0;j<nbc;j++)
		{
		  tr<<law[j]<<" ";
		}
	      tr<<endl;
	    }
	}
      tr.close();
      cout<<"Output file: "<<"trace_dist_"<<num<<".out"<<endl;

      delete[] law;
      delete[] dist;
    }
  return 0;
}

//===========================================================================================
//===========================================================================================

int Drifting_Markov::distrib_evol(int num, unsigned long in, unsigned long out)
{
  if(VERBOSE)
    {
      cout<<"Evolution of distributions..."<<endl;
    }
  if(_order==0)
    {
      int i,j;
      unsigned long t;
      unsigned long n=out-in;
      //For the too long sequence
      int pas= _n/10000 +1; //"+1" for sequence size smaller than 10000
      int nbc=_alphabet_size;
      int nbl= int(pow(double(_alphabet_size),_order));
 


      stringstream trace_file;
      trace_file<<"trace_dist_segment_"<<num<<".out";

      ofstream tr;
      tr.open(trace_file.str().c_str());

      for(t=in;t<out;t=t+pas)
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
       cout<<"Output file: "<<"trace_dist_segment_"<<num<<".out"<<endl;
    }
  else
    {
      int i,j;
      unsigned long t;
      unsigned long n=out-in;
      //For the too long sequence
      int pas= _n/10000 +1; //"+1" for sequence size smaller than 10000
      int nbc=_alphabet_size;
      int nbl= int(pow(double(_alphabet_size),_order));
      Markov Pi_t(_alphabet_size,_order);
  
      stringstream trace_file;
      trace_file<<"trace_dist_segment_"<<num<<".out";

      ofstream tr;
      tr.open(trace_file.str().c_str());
  
      for(i=0;i<nbl;i++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      Pi_t(j+nbc*i)=Pi(in,i,j);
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
      tr<<in<<" ";
      for(j=0;j<nbc;j++)
	{
	  tr<<law[j]<<" ";
	}
      tr<<endl;
   
      double * dist= new double[_alphabet_size];
      for (i=0;i<_alphabet_size;i++)
	{
	  dist[i]=law[i];
	}
  
      //Distributions
      for(t=in+1;t<out;t++)
	{
	  for(j=0;j<nbc;j++)
	    {
	      law[j]=0;
	      for(i=0;i<nbl;i++)
		{
		  law[j]+=dist[i]*Pi(t,i,j);
		}
	      dist[j]=law[j];
	    }

	  //Print trace file 
	  if((t%pas)==0)
	    {
	      tr<<t<<" ";
	      for(j=0;j<nbc;j++)
		{
		  tr<<law[j]<<" ";
		}
	      tr<<endl;
	    }
	}
      tr.close();
      cout<<"Output file: "<<"trace_dist_segment_"<<num<<".out"<<endl;

      delete[] law;
      delete[] dist;

    }
  return 0;
}




//===========================================================================================

int Drifting_Markov::simulation(char * alphabet_file, ofstream& sim)
{
  Translator alpha(alphabet_file);
  int i,j;
  unsigned long t;
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  sim<<">simulation"<<endl;

  if(_order==0)
    {
      
      int prec;
      string letter;
      double * vect= new double [nbc];
      for(t=_order;t<_n;t++)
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
	      Pi_0(j+nbc*i)=Pi(0,i,j);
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
      for(t=_order;t<_n;t++)
	{
	  for(i=0;i<nbc;i++)
	    {
	      vect[i]=Pi(t,prec,i);
	    }
	  //letter/cod with probabilities vect
	  //Stock in prec
	  //prec is prefix cod (cod begin at 0)
	  prec=Multinomial_1_Draw(nbc, vect);
	  letter=alpha.int_to_str(prec);
	  sim<<letter;
	}  
      delete[] mu_0;
      delete[] vect;
    }
   return 1;
}


//Sequence size
unsigned long Drifting_Markov::length()
{
  unsigned long n;
  n=_n;
  return n;
}

//Order
int Drifting_Markov::order()
{
  int n;
  n=_order;
  return n;
}

//Alphabet_size
int Drifting_Markov::alphabet_size()
{
  int n;
  n=_alphabet_size;
  return n;
}



int Drifting_Markov::print_Pit(unsigned long t, ofstream& pit)
{
  int nbc=_alphabet_size;
  int nbl= int(pow(double(_alphabet_size),_order));
  int i,j;
  double verif;
  //Warning sequence size - 1 
  //if(VERBOSE)
  //  {
  //    pit<<endl<<"Transition Matrix Pi_"<<t<<"/"<<_n-1<<endl; 
  //    pit<<"------------------------"<<endl;
  //  }
  for(i=0;i<nbl;i++)
    {
      verif=0;
      for(j=0;j<nbc;j++)
	{
	  pit<<Pi(t,i,j)<<" "; 
	  verif+=Pi(t,i,j);
	} 
      //pit<<endl; 
      pit<< "Total = "<<verif<<endl;
    }
  pit<<endl;
  return 0;
}


//###########################################################################################

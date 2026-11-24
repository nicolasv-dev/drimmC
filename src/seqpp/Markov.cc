#include <seqpp/Markov.h>

const int LOG_EPS = 40;





Markov::Markov()
{
  _size=0;
  _order=0;
  _nPi=0;
  _nMu=0;
  _rank=0;
  _trans =NULL;
  _jump = 0;
  _Pi=NULL;
  _Mu=NULL;
 
}

Markov::Markov( short size, short order)
{  
  int i;
  _size = size;
  _order = order;
  _jump = ( 1-(long)pow(double(_size),_order+1) )/( 1-_size ) -1;
  _rank = 0 ;

  _nMu = _size;
  for( i=1; i<_order; i++ )  
    _nMu *= _size; 
  _nPi = _nMu * _size;


 _trans =NULL;
 
 _Pi = new double[_nPi];
 _Mu = new double[_nMu];

}




Markov::~Markov()
{ 
  if (DEBUG>0)
    cout<<">>>>>>>>>> Delete Markov ----------"<<endl;
  if(_Pi!=NULL)
    {
      delete []_Pi;
    }
  
  if(_Mu!=NULL)
    {
      delete []_Mu;
    }
  
  if (DEBUG>0)
    cout<<">>>>>>>>>> END Delete Markov ----------"<<endl;
}


/*-----------------------------------------------------------------------*/

 // void  Markov::compute_stat_law( bool force )
 // {  
 //   long i,j;   
   

 //  //Big Matrix with zeros
 //  long l= pow(_size,_order)* pow(_size,_order);
 //  double * Pi = new double[l];
 //  //for (i =0;i<l;i++)
 //  //  {
 //  //    Pi[i]=0;
 //  //  }

 //  memset(Pi,0,l*sizeof(double));
 
 //  int m= pow(_size,_order+1);
 //  int n= pow(_size,_order);
 //  i=0;
 //  j=0;
 //  while (i<m)
 //    {
 //       Pi[j]=_Pi[i];
 //      i++;
 //      j++;
 //      if(_order!=1 && j%_size==0 && j%n != 0)
 // 	{
 // 	  j=j+n;
 // 	}

 //    }

 // // Solve of systems to obtain coefficients of t
 //  int * ipiv = new int[_nMu];
 //  int N=_nMu, nrhs=1, lda=N, ldb=N, info; 

 //  // Matrix (Pi -I) minus one line and vecteur (1 ... 1) and transpose
 //  double * A= new double[N*N];
 //  for (i=0;i<N;i++)
 //    {
 //      for(j=0;j<N;j++)
 // 	{
 // 	  A[i*N+j]=Pi[i*N+j];
 // 	}
 //    }
    
 //  for (i =0;i<N;i++)
 //    {
 //      A[i*N+i]-=1;
 //    }
  
 //  for(j=0;j<N;j++)
 //    {
 //      A[j*N+N-1]=1;
 //    }


 //  // Vector (0 ... 0 1)
 //  for(i=0;i<N-1;i++)
 //    {
 //      _Mu[i]=0;
 //    }
 //  _Mu[N-1]=1;

 
 //  // Solve for stationnary law
 //  dgesv_( N, nrhs, A, lda, ipiv, _Mu, ldb, info );  

 //  delete[] A;
 //  delete[] ipiv;
 //  delete[] Pi;

 // }

/*-----------------------------------------------------------------------*/

// Mu[0]: eigen vector of _Pi[1]*_Pis[2]*_Pis[0] and 
// Mu[1]=Mu[0]*_Pis[1] and Mu[2]=Mu[1]*_Pis[2]
void  Markov::compute_stat_law( bool force )
{  
  int i,j;
  short p;
  double sum;/* pour des produit scalaires */
  double **v; /* contient le vecteur propres */
  double ***V;/* tableau contenant les évaluations de v successives */
  double **H;/* matrice de Hessenberg; une version tronqué devra être passée à hqr2 */
  double **w;/* stocker un produit A*v */
  double *vect_vp;/* contenir un vecteur propre de H */
  double test=1.0;
  double vp,old_vp; /* valeurs de vp */
  long h,k;/* longueur de mot et taille de l'alphabet */
  long dim_vect, dim_line;/* dimension des vecteurs et nombre de lignes dans un vecteur sous la bonne forme */
  long line,shift; /* indice de ligne pour un vecteur */
  long iter=0;/* nombre d'itération */
  long m=0;/* dimension du sous-espace de Kyrov */
  bool random=true;

  // ajouts
  int _phase =1;
  // DRIMM 2.7: _Mu is already allocated by Markov(size, order); it was reallocated
  // here at each call without being freed (memory leak).
  if (_Mu==NULL)
    _Mu= new double[_nMu];
  double **_Mus;
  double **_Pis;
  _Pis = new double*[_phase];
  for (p=0; p<_phase; p++)
    {
      _Pis[p] = new double[_nPi];
      for (i=0; i<_nPi; i++)
	{
	  _Pis[p][i] = _Pi[i];
	}
    }
  short _prevPhase = 0;
  // FIn ajouts
  
  if ( (!isMu()) || (force) ){

    // if (!isMu()){
    _Mus = new double*[_phase];
    for (p=0; p<_phase; p++)
      {
	_Mus[p] = new double[_nMu];
      }
    //}
      
    k = _size;
    h = _order+1;
    dim_line = _nMu/_size;
    dim_vect = _nMu*_phase;

    /* allocation de l'espace mémoire et branchement pour w */
    w = new double*[_phase];
    w[0] = new double[_phase*_nMu];
    for (p=1;p<_phase;p++)
      w[p] = w[p-1]+_nMu;

    /* allocation de l'espace mémoire et branchement pour v */
    v = new double*[_phase];
    v[0] = new double[_phase*_nMu];
    for (p=1;p<_phase;p++)
      v[p] = v[p-1]+_nMu;

    /* allocation de l'espace mémoire pour vect_vp de dim MMAX */
    vect_vp = new double[ARNOLDI_MMAX];

    /* allocation de l'espace mémoire pour H de dim MMAX+1,MMAX */
    H = new double*[ARNOLDI_MMAX+1];;
    H[0] = new double[ARNOLDI_MMAX*(ARNOLDI_MMAX+1)];
    /* branchement */
    for (i=1; i<ARNOLDI_MMAX+1; i++)
      H[i] = H[i-1] + ARNOLDI_MMAX;
  
    /* allocation de l'espace pour V */
    V = new double**[ARNOLDI_MMAX+1];
  
    /* recupération de v dans global si non NULL */
    /* si NULL, initialisation aléatoire de norm 1 */
    if (random)
      {
	//srand();
	/* initialisation aléatoire */
	for (i=0; i<dim_vect; i++)
	  v[0][i]=1./dim_vect; //(double)rand()/(double)RAND_MAX;
	/* normalisation */
	//normalize(dim_vect,v[0]);
      } 
    //--------------------------------------------
  
    /* tant que l'approximation n'a pas la précision requise */
    while (test>ARNOLDI_PRECISION)
      {
	/* on itère */
	iter++;
      
	/* si ce n'est pas la première itération */
	/* on fait des chose, à voir plus tard */
	/* on (re)-initialise V ; (re si un tour complet) */
	if (iter!=1)
	  {
	    /* on calcule v = V(:,1,m).vect_vp bien de dim_vect */
	    for (i=0; i<dim_vect; i++)
	      {
		sum=0;
		for (j=0; j<m; j++)
		  sum += V[j][0][i]*vect_vp[j];
		v[0][i]=sum;
	      }
	    /* on libère les V[i] en les mettant tous à NULL */
	    /* le mettre à NULL sans doute inutile par la suite */
	    //	  for (i=0; i<ARNOLDI_MMAX+1; i++) 
	    for (i=0; i<m+1; i++) 
	      {
		delete []V[i];
		V[i]=NULL;
	      }
	  }

	/* on met la dim du Kyrov à 1 */
	m=1;
	/* on calcule w=A*v */
	if (h==2) {  //cas ordre==1
	  //cout<<"h=2! dim_vect=%i\n"<<dim_vect;
	  for (p=0; p<_phase; p++) 
	    for (i=0; i<_nMu; i++) {
	      w[p][i] = 0.;
	      for (j=0;j<k;j++)		
		w[p][i] += _Pis[p][j*_size + i]*v[_prevPhase][j];
	    }
	  //cout<<"fin prod\n"<<endl;
	} else { //car ordre>1     XXX CALCUL DE w : OK
	  for (p=0;p<_phase;p++) {
	    line=0;
	    shift=0;
	    for (i=0; i<_nMu; i++) {
	      w[p][i]=0.;
	      for (j=0;j<k;j++)
		w[p][i] += _Pis[p][(j*dim_line+shift)*_size + line]*v[_prevPhase][j*dim_line+shift];
	      line++;
	      if (line==k) {
		line=0;
		shift++;
	      }
	    }
	  }
	}
  
	/* on recopie v dans V[0] en allouant */
	/* allocation de la mémoire et branchement */
	V[0]=new double*[_phase];
	V[0][0]=new double[dim_vect];
	for (p=1;p<_phase;p++)
	  V[0][p] = V[0][p-1]+_nMu;
	for (i=0; i<dim_vect; i++)
	  V[0][0][i]=v[0][i];
	/* on calcule v'*w qu'on affecte en H[0][0]*/
	H[0][0]=scal_prod(dim_vect,v[0],w[0]);
	/* on calcule w=w-H[0][0]*v */
	for (i=0; i<dim_vect; i++)
	  w[0][i]-=H[0][0]*v[0][i];
	/* on met sa norme en H[1,0] */
	H[1][0]=sqrt(scal_prod(dim_vect,w[0],w[0]));
	/* on copie w./H[1][0] dans V[1] qu'il faut allouer */
	/* allocation de la mémoire */
	V[1] = new double*[_phase];
	V[1][0] = new double[dim_vect];
	for (p=1;p<_phase;p++)
	  V[1][p] = V[1][p-1]+_nMu;
	for (i=0; i<dim_vect; i++)
	  V[1][0][i]=w[0][i]/H[1][0];
	/* H[0,0] est nouvelle vp */
	vp=H[0][0];
	/* ancienne vp est nouvelle */
	old_vp=vp;

	/* début de la boucle secondaire dim Kyrov variant de 2 à ARNOLDI_MMAX */
	while ( (m<ARNOLDI_MMAX) && (test>ARNOLDI_PRECISION) )
	  {
	    /* on incrémente iter et m */
	    m++;
	    iter++;

	    /* on répète le cas précédent mais en toute généralité */

	    /* on calcule w=A'*V[m-1] */
	    if (h==2) {
	      for (p=0;p<_phase;p++)
		for (i=0; i<_nMu; i++) {
		  w[p][i]=0.;
		  for (j=0;j<k;j++) 
		    w[p][i] += _Pis[p][j*_size +i]*V[m-1][_prevPhase][j];
		}
	    } else {
	      for (p=0;p<_phase;p++) {
		line=0;
		shift=0;
		for (i=0; i<_nMu; i++) {
		  w[p][i] = 0.;
		  for (j=0;j<k;j++) 
		    w[p][i] += _Pis[p][(j*dim_line+shift)*_size +line]*V[m-1][_prevPhase][j*dim_line+shift];
		  line++;
		  if (line==k) {
		    line=0;
		    shift++;
		  }
		}
	      }
	    }
	  
	    /* on met à jour les H(1:m,m) avec les bon produits scalaires */
	    for (i=0; i<m; i++)
	      {
		/* H[i][m-1] = V[i]'.w */
		H[i][m-1]=scal_prod(dim_vect,V[i][0],w[0]);
		/* on calcule w=w-H[i][m-1]*V[i] */
		for (j=0; j<dim_vect; j++)
		  w[0][j] -= H[i][m-1]*V[i][0][j];
	      }
	    /* on met sa norme en H[m,m-1] */
	    H[m][m-1]=sqrt(scal_prod(dim_vect,w[0],w[0]));
	    /* on copie w./H[m][m-1] dans V[m] qu'il faut allouer */
	    /* allocation de la mémoire */
	    V[m] = new double*[_phase];
	    V[m][0] = new double[dim_vect];
	    for (p=1;p<_phase;p++)
	      V[m][p] = V[m][p-1] + _nMu;
	    for (i=0; i<dim_vect; i++)
	      V[m][0][i]=w[0][i]/H[m][m-1];


	    /* on récupère vp et vect_vp via hqr2 */
	    /* par une fonction max_eigen */
	    /* qui ne crée pas de mémoire */
	    /* vect_vp sera de taille ARNOLDI_MMAX */
	    vp  = max_eigen(m,H,vect_vp);
	  
	    /* on met à jour le test */
	    if ( vp-old_vp>0 )
	      test = vp-old_vp;
	    else
	      test = old_vp-vp;
	    //cout<<old_vp<<" - "<<vp<<" ->test : "<<test<<endl;
	    /* la nouvelle vp est placée dans l'ancienne */
	    old_vp=vp;

	    /* si iter est trop grand, on met test à 0 pour sortir */
	    if (iter>=ARNOLDI_MAX_ITER)
	      { 
		cerr<<"arnoldi: no convergence, too many itérations !"<<endl;
		cerr<<"increase ARNOLDI_MMAX & ARNOLDI_MAX_ITER in Arnoldi_const.h"<<endl;
		exit(1);
		test=0;
	      }
	  }
      }
    /* fin des itérations */

    /* on calcule v = V(:,1,m).vect_vp bien de dim_vect */
    for (i=0; i<dim_vect; i++)
      {
	sum=0.;
	for (j=0; j<m; j++)
	  sum += V[j][0][i]*vect_vp[j];
	v[0][i]=sum;
      }
    /* on libère la mémoire allouée localement */
  
    /* libération de V */
    for (i=0; i<m+1; i++)
      if (V[i]!=NULL)
	{
	  delete [] V[i][0];
	  delete [] V[i];
	}
    delete []V;
  
    /* libération de H */
    delete []H[0];
    delete []H;
  
    /* libération de w */
    delete []w[0];
    delete []w;

    /* libération de vect_vp */
    delete []vect_vp;

    // chaque distribution stationnaire doit sommer à 1.
    for (p=0;p<_phase;p++)
      {
	normalize_2_unit(_nMu,v[p]);
	for (i=0;i<_nMu;i++)
	  {
	    _Mus[p][i] =  v[p][i];
	    _Mu[i] = _Mus[p][i]; //ajout
	  }
      }

    delete []v[0];
    delete []v;

    //   if (_phase == 1){
    //     for(i=0; i<_nMu;i++)
    //       _Mus[0][i] = 0.25;
  
    //     arnoldi( _size, _Pis[0], _Mus[0],  _order, true );
    //   }
    //   else{
    //     cerr<<"Not yet implemented for PhasedMarkov: uniform stationnary distrib"<<endl;
    //     // En attendant gaudot, on fixe arbitrairement les dist. stat. _Mu
    //     for (p=0; p<_phase; p++)
    //       for (i=0; i<_nMu; i++)
    // 	_Mus[p][i] = 1./_nMu;  //TEMP
    //   } 

    //delete
    if (_Mus)
      {
	for (int p=0;p<_phase;p++)
	  delete []_Mus[p];
	delete []_Mus;
      }
    // _Mus = NULL;

  }

  // DRIMM 2.7: _Pis (copy of _Pi) was never freed (memory leak).
  for (p=0; p<_phase; p++)
    delete [] _Pis[p];
  delete [] _Pis;
}


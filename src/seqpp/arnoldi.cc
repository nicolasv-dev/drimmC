#include <seqpp/arnoldi.h>

/* fonction calculant les valeurs propres et vecteurs propres d'une */
/* matrice hessienne H stockés (respectivement) dans values et vectors */
/* cette fonction utilise la fonction fortran hqr2 */
/* values doit être de taille (n,2) et vectors de taille (n,n) */
/* n étant l'ordre de la matrice H */
/* ces structure doivent avoir été crées au préalable */
/* la fonction retourne ierr la valeurs de retour de hqr2 */
/* attention on doit passer la matrice H transposée !! */
long hqr2(long n,double **H,double **values,double **vectors)
{
  long i,j,k; /* indices pour les matrices */
  double h[HQR2_NMAX],re[HQR2_NMAX],im[HQR2_NMAX],z[HQR2_NMAX]; /* variables pour hqr2 */
  long low,igh,nm,ierr; /* variables pour hqr2 */

  /* initialisation des variables pour hqr2 */
  nm=n;
  low=1; igh=n; /* pour nobalancing */
  
  /* copie de H dans h */
  k=0;
  for (i=0; i<n; i++)
    for (j=0; j<n; j++)
      {
	/* attention il faut transposer */
	h[k]=H[j][i];
	k++;
      }

   /* initialisation de z à Id d'ordre n */
  for (i=0; i<n; i++)
    for (j=0; j<n; j++)
      {
	if (i==j)
	  z[i+n*j]=1;
	else
	  z[i+n*j]=0;
      }
  
  /* appel de hqr2 */
  hqr2_(&nm,&n,&low,&igh,h,re,im,z,&ierr);

  /* recupération des résultats */
  for (i=0; i<n; i++)
    {
      values[i][0]=re[i];
      values[i][1]=im[i];
    }
  for (i=0; i<(n*n); i++)
    vectors[0][i]=z[i];

  /* retour de ierr, la valeur de retour de hqr2 */
  return ierr;
}

/* fonction calculant le produit scalaire de deux vecteurs de type double* */
/* et retournant sa valeur, la longueur n des vecteurs doit être précisée */
double scal_prod(long n,double *v1,double *v2)
{
  double res;
  long i;

  res=0;
  for (i=0; i<n; i++)
    {
      res+=v1[i]*v2[i];
    } 
  return res;
}

/* fonction normalisant un vecteur de taille n de type double* */
/* a norme est euclidienne */
void normalize(long n,double *v)
{
  double norm;
  long i;
  
  norm=sqrt(scal_prod(n,v,v));

  for (i=0; i<n; i++) v[i]/=norm;
}


void  normalize_2_unit(long n,double *v)
{
  double sum=0;
  long i;
 
  for (i=0; i<n; i++) sum+=v[i];
  for (i=0; i<n; i++) v[i]/=sum;
}

 
/* fonction affectant à vect_vp le vecteur propre correspondant à la plus */
/* grande vp de H, affectant à vp cette valeurs propre et retournant FALSE */
/* s'il n'y a pas de vp réelle positive il prend la première vp complexe */
/* et le vect associé et retourne TRUE pour indiquer un problème */
/* si aucune vp n'a de Re() > 0 la fonction exit(1) avec message */
double max_eigen(long m,double **H, double *vect_vp)
{
  double **values,**vectors; /* pour récupérer les vp et vect_p */
  long i; /* indice pour boucle */
  double *position; /* pour branchement */
  
 
  /* allocation de la mémoire pour values et vectors */
  values=(double**)malloc(m*sizeof(double*));
  position=values[0]=(double*)malloc(m*2*sizeof(double));
  for (i=0; i<m; i++)
    {
      values[i]=position;
      position+=2;
    }
  vectors=(double**)malloc(m*sizeof(double*));
  position=vectors[0]=(double*)malloc(m*m*sizeof(double));
  for (i=0; i<m; i++)
    {
      vectors[i]=position;
      position+=m;
    }

  /* appel de la fonction hqr2 */
  hqr2(m,H,values,vectors);

  
  double vp2 = 0;
  double vp = 0;
  long index=-1; /* position de la vp choisie */
  double module;
  for (i=0; i<m; i++){
    module = sqrt( values[i][0]*values[i][0] + values[i][1]*values[i][1] );
    if ( module>vp ){
      //--------
      vp2 = vp;
      vp = module;
      //--------
      //index2 = index;
      index = i;
      //--------
    }
    else if ( module>vp2 ){
      //--------
      vp2 = module;
      //index2 = i;
      //--------
    }
  }  
  

  if (index == -1)
    {
      cerr<<"error in max_eigen"<<endl;
      exit(1);
    }

  /* on copie le vecteur propre correspondant à l'index dans vect_vp */
  for (i=0; i<m; i++)
    vect_vp[i]=vectors[index][i];

  /* libération de l'espace mémoire occupé par values et vectors */
  free(values[0]);
  free(values);
  free(vectors[0]);
  free(vectors);

  return vp;
}

#ifndef _AUTOMATE_
#define _AUTOMATE_

typedef struct _etat {
  int nom;
  int* cibles;
  char terminal; 
} Etat;

typedef Etat* Automate;

Automate creer_automate(char*, char*, int, int*);
void ecrire_automate(Automate, char*, char*, int, int);
int* get_automate(Automate, char*, int, int);

#endif

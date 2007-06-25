#ifndef TOOLS_H
#define TOOLS_H

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <iostream>
#include <fstream>
#include <string>
#include <iomanip>
#include <seqpp/SequenceSet.h>
#include <seqpp/Markov.h>
#include <sstream>

using namespace std;

double factorielle(int n);
double lnfactorielle(int n);
double comb(int n, int p);
double lncomb(int n, int p);
int compare(char * a, char * b);
int Multinomial_1_Draw ( int dim, double * param );
double amat(double t);
double bmat(double t);

#endif //TOOLS_H

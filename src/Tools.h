/* Tools.h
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

#ifndef TOOLS_H
#define TOOLS_H

#include <cstdio>
#include <cstdlib>
#include <cctype>
#include <cmath>
#include <math.h>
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
void normalA(double *** A, int nbl, int nbc, double AMIN);
void normalB(double *** B, int nbl, int nbc, double BMIN, double BMAX);
void decompose(int u, int order, int size, int * tab);
bool is_number(const std::string& s);
void product(double **M, double **Pi,double **MPi,int alphabet_size, int order);
void product(double **A, double **B,double **AB, int nbl,int nbc, int nb);
void product(double *A, double **B,double *aB, int nbc, int nb);
void product(double **A, double *b,double **Ab, int nbl, int nb);
double product(double *a, double *b, int nb);

// Reading of a configuration (model) file, with checks (DRIMM 2.8): the
// programs stop with an explicit error on a malformed or truncated file
// instead of computing with garbage values.
void config_error(const char * file, const string & message);
template <class T> void config_read(istream & cf, T & x, const char * file, const char * what)
{
  if (!(cf >> x))
    {
      config_error(file, string("cannot read the ") + what
		   + (cf.eof() ? " (file truncated)" : " (not a number)"));
    }
}
int config_method(const char * file);
void config_check_header(const char * file, int alphabet_size, long n, int order, int degree);
void config_check_end(istream & cf, const char * file);

#endif //TOOLS_H

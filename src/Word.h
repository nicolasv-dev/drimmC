/* Word.h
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

#ifndef WORD_H
#define WORD_H

#include <Drifting_Markov.h>

using namespace std;

//Exact law of the context (X_{t-k+1}, ..., X_t) of a DMM of order k, propagated forward
//from t = k-1, where (X_0, ..., X_{k-1}) follows the stationary law of Pi_{(k-1)/n}
//(DRIMM 2.8.3). Positions must be asked in increasing order (otherwise the law is
//computed again from the beginning).
class ContextLaw
{
private:
  Drifting_Markov & _DMM;
  long _t;
  double * _nu;
  double * _nu2;
  void start();

public:
  int order;    //k
  int A;        //alphabet size
  int nbl;      //A^k
  ContextLaw(Drifting_Markov & DMM);
  virtual ~ContextLaw();
  //Law of (X_{T-k+1}, ..., X_T), T >= k-1
  const double * at(long T);
  Drifting_Markov & dmm() { return _DMM; }
};

class Word
{
  
private:
  
  int _length;
  char* _word;
  Translator * _alphabet;

public:

  Word(const char * word, char *fa);
  virtual ~Word();  

  //Exact probability that Word occurs at position s of the DMM (DRIMM 2.8.3; 2.8.2
  //replaced the law of the first k letters by the stationary law of Pi_{s/n})
  double proba(long s, ContextLaw & L);
 
  //Expectation of Word in a DMM of size n
  double expect(long n, Drifting_Markov & DMM);

  //Word length
  int length();

};


#endif //WORD_H

#ifndef WORD_H
#define WORD_H

#include <Drifting_Markov.h>

using namespace std;

class Word
{
  
private:
  
  int _length;
  char* _word;
  Translator * _alphabet;

public:

  Word(const char * word, char *fa);
  virtual ~Word();  

  //Probability of Word at position t of a DMM
  double proba(unsigned long t, Drifting_Markov & DMM); 

  //Expectation of Word in a DMM of size n
  double expect(unsigned long n, Drifting_Markov & DMM);

  //Word length
  int length();

};


#endif //WORD_H

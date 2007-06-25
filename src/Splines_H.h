#ifndef SPLINES_H_H
#define SPLINES_H_H

#include <Drifting_Markov.h>

using namespace std;

//===============================

class Splines_H : public Drifting_Markov
{

private:
  int _degree;                     //Degree d of splines = 3
  int _N;                          //Number N of regions 
  int _K;                          //Number of parameters of the model                               
  double **** _TM;                 //Drifting Markov : table of all matrices H_i^k-, H_i^k+ 

public:

  //---------------//
  // Constructeurs //
  //---------------//
  
  Splines_H(const Sequence & seq, int N);
  Splines_H(const SequenceSet & seqset, int N);
  Splines_H(char * config_file);

  //Copy constructor
  Splines_H(Splines_H & C);

  //-------------//
  // Destructeur //
  //-------------// 

  virtual ~Splines_H();

  //----------//
  // Méthodes //
  //----------//

  //Number of parameters = k
  virtual int nb_param();

  //+++++++++++++
  //Quadratic distance between this._TM and C._TM
  int mean_distance(Splines_H & C);  
  //+++++++++++++  

  //Pi_t(u,v) where code=code(uv)
  //Warning: Code of aaa = 0.
  virtual double Pi(int t, int code);

  //Pi_t(i,j)
  //0<=i<=nbl-1 and 0<=j<=nbc-1
  virtual double Pi(int t, int i, int j); 
 
  //Degree
  virtual int degree();

  //Edit a configuration file of the DMM
  virtual int config_file(ofstream& cf);

  //All informations in fr file
  virtual int printinfo(const Translator & alpha, ofstream& fr);

  //All informations in fr file (only the sequence name in addition)
  virtual int printinfo(const Sequence & seq, ofstream& fr);

};
//===========================

#endif //SPLINES_H_H

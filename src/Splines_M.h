#ifndef SPLINES_M_H
#define SPLINES_M_H

#include <Drifting_Markov.h>

using namespace std;

//===============================

class Splines_M : public Drifting_Markov
{

private:
  int _degree;         //Degree d of splines
  int _N;              //Number N of regions  
  int _K;              //Number of parameters of the model                  
  double **** _TM;     //Drifting Markov : table of all matrices Mi_j (d+1) matrices for each region

public:

  //---------------//
  // Constructeurs //
  //---------------//
  
  Splines_M(const Sequence & seq, int degree, int N);
  Splines_M(const SequenceSet & seqset, int degree, int N);
  Splines_M(char * config_file);

  //Copy constructor
  Splines_M(Splines_M & C);

  //-------------//
  // Destructeur //
  //-------------// 

  virtual ~Splines_M();

  //----------//
  // Méthodes //
  //----------//

  //Number of parameters = k
  virtual int nb_param();

  //+++++++++++++
  //Quadratic distance between this._TM and C._TM
  int mean_distance(Splines_M & C);  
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

#endif //SPLINES_M_H

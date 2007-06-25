#ifndef POLYNOMIAL_H
#define P0LYNOMIAL_H

#include <Drifting_Markov.h>

using namespace std;

//===============================

class Polynomial : public Drifting_Markov
{

private:
 
  int _degree;                     //Degree of polynom
  int _nbM;                        //Number of points of support (or degree of polynom +1)
  int _K;                          //Number of parameters of the model (_K = _nbM * nbl * (nbc-1))
                                   //nbl = _alphabet_size^_order, nbc = _alphabet_size
  double *** _TM;                  //Drifting Markov : table of all matrices Pi_i 
  double ** _A;                    //Coefficients of t : table for each matrix Pi_i
  double *** _E;                   //Table of expectation matrices
  double *** _V;                   //Table of variance matrices

  //all must be initialized : for expectation and variance
  int esperance_point();
  int variance_point();

public:

  //---------------//
  // Constructeurs //
  //---------------//
  
  //DMM from one sequence
  Polynomial(const Sequence & seq, int degree, bool Esperance, bool Variance);
  
  //DMM from a group of sequences (mean Pi_t)
  Polynomial(const SequenceSet & seqset, int degree, bool Esperance, bool Variance);

  //DMM from a config_file
  Polynomial(char * config_file);

  //Copy constructor
  Polynomial(Polynomial & C);


  //-------------//
  // Destructeur //
  //-------------// 

  virtual ~Polynomial();

  //----------//
  // Méthodes //
  //----------//
  
  //Number of parameters = k
  virtual int nb_param();

  //+++++++++++++
  //Quadratic distance between this._TM and C._TM
  int mean_distance(Polynomial & C);  
  //+++++++++++++  

  //Pi_t(u,v) where code=code(uv)
  //Warning: Code of aaa = 0.
  //0 <= t <= _n-1
  virtual double Pi(int t, int code);

  //Pi_t(i,j)
  //0<=i<=nbl-1 and 0<=j<=nbc-1
  //0<=t<=_n-1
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

#endif //POLYNOMIAL_H

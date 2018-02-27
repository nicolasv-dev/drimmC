/* seqpp/Markov.h
 *
 * Copyright (C) 2003 Laboratoire Statistique & Génome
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

/*!
 \file
  \author David Robelin - Vincent Miele
  \brief  Phased Markov model

   01/2004
*/

#ifndef SEQPP_MARKOV_H
#define SEQPP_MARKOV_H

using namespace std;
#include <unistd.h>
#include <seqpp/SequenceSet.h>
#include <seqpp/arnoldi.h>
#include <vector>
#include <string>

#include <gsl/gsl_sf_gamma.h>

//===========================================
// Lapack functions to solve linear systems
//===========================================

// System AX=B 
extern "C" { void dgesv_(int& n, int& nrhs, double* a, int& lda, int * ipiv, 
             double* b, int& ldb, int& info); }




class Markov
{

public :

  
  //! Constructor 5 : Default constructor
  Markov();

  //! Constructor 6 : Minimal Constructor
  /*!
    Initialises the constants of the model but not the matrices nor the stat laws
    \param size alphabet size
    \param order markovian order
    \param phase selected phase
    \param alloc true for matrices memory allocation
   */
  Markov( short size, short order);

  
  //! Destructor
  virtual ~Markov();
  


  //---------------------------------------
   //! access to the numphase-th markov matrix
  const double * markov_matrix() const{
       return _Pi;
   }
  

  //---------------------------------------
  //! Compute the stationnary laws
  
  void compute_stat_law( bool force=false );
 
 //---------------------------------------
  //! link to a Translator object to use proba methods with strings 
  void link_to_translator( const Translator & trans ){
    _trans = &trans;
  }


  //---------------------------------------
  //! size of the stat law vector
  int nMu() const { return(_nMu); }
  //! size of the matrix
  int nPi() const { return(_nPi); }

  //! Access to Markov matrix Pi
  /*!
    \param index index of the word
  */
  double Pi(int index) const { 
    return(_Pi[index]); 
  }
  //! () operator for Markov matrix Pi elements
  /*!
    \param index index of the word
  */
  double & operator() (int index){ 
    return(_Pi[index]); 
  }

  //! Access to stationnary vector Mu elements
  /*!
    \param index index of the word
  */
  double Mu(int index) const { 
    return(_Mu[index]); 
  }  
    
  //---------------------------------------
  /*! _Pi == NULL ?*/
  bool isPi() const { return(_Pi != NULL);};
  /*! _Mu == NULL ?*/
  bool isMu()  const { return(_Mu != NULL);};


 protected :
  
 
    //!Size of the alphabet
  short _size; 
  
  //!Order of the model (the same at each phase)
  short _order;
  
  //!Dim of Pi :_size^(_order+1)
  long _nPi; 

  //!Dim of Mu :_size^_order 
  long _nMu; 
 
  //!How many steps to converge to Mu ?
  int _rank;

  //!jump to the codes of _order+1 letters when Sequence-like code
  long _jump;

  //! link to a translator object for the use of proba methods
  const Translator * _trans;
 
  //! Pointer to "Matrix" (in a vector format) of transition probabilities (=_Pis[0])
  double *_Pi;
  
  //!Vector of stationnary probabilities  (=_Mus[0])
  double *_Mu; 
  
};


#endif/*SEQPP_PHASEDMARKOV_H*/



#ifndef SEQPP_SEQUENCESET_H
#define SEQPP_SEQUENCESET_H

#include <cstring>
#include <seqpp/Sequence.h>
#include <seqpp/Translator.h>
#include <seqpp/Coder.h>

class SequenceSet
{

 protected :
    
    //! Associated alphabet
    const Translator *_transl; 
    
  //! number of possible observable value
  short _nmodal;
 
  //! Order of the model
   short _order;
 //! markovian coder associated to the order of the sequence
  Coder * _coder;
  //! true if _coder is build in the class
  bool _coder_in;

  //! Number of sequences in the array
  int _nb_seq;
  
  //! Total length
  long _total_length;
    
  //! Maximum length of a sequence
  long _length_max;
    
  //! Array of sequences 
  Sequence * * _array_seq;
  
private :
 
  //! current number max of sequence
   int _tmp_nb_seqmax;

   //! Method for constructors to read a Fasta flow
   int read_fasta( ifstream & f,  const string & name_file ="noname");
  
   //! return the max length for the count 
   virtual long tell_max_count() const{
     return _total_length;
   }

 
public :
  
  SequenceSet (){
    _transl=NULL;_nmodal=0;_nb_seq=0;_total_length=0;_length_max=0;_array_seq=NULL;_tmp_nb_seqmax = 0;
  }


 //! \brief constructor with a alphabet-needed file  
     /*!  
     \param seq_list_file file, among the 3 possibilities of files.
     \param alpha_file file for initializing the alphabet (see Translator doc)
     \param order Markovian order,
     \param nbseq number of sequences
     */
     SequenceSet ( const string & seq_list_file,
		   const string & alpha_file, 
		   short order,
		   int nbseq = BUFFERSEQ );
     
     //! \brief constructor with a alphabet-needed line2parse
     /*!  
     \param seq_list_file file, among the 3 possibilities of files.
     \param mode number of char for a token in the alphabet
     \param line2parse string for initializing the alphabet (see Translator doc)
     \param case_sensitivity true for being case sensitive
     \param order Markovian order,
     \param nbseq number of sequences
     */     
     SequenceSet ( const string & seq_list_file, 
		    short mode, 
		    const string & line2parse,
		    bool case_sensitivity,
		    short order,
		    int nbseq = BUFFERSEQ ); 

     // copy constructor 
     //SequenceSet( const SequenceSet & set );
     
     // destructor

  //! destructor
  virtual ~SequenceSet(){  
    //if (DEBUG>0)
    // cout<<">>>>>>>>>> Delete PrimarySequenceSet ----------"<<endl;      
    for ( int i=0 ; i<_nb_seq ; i++ )
      {
	delete _array_seq[i];
      }
    delete [] _array_seq;
    delete _transl;
    // DRIMM 2.7: the Coder built by the constructors was never freed (memory leak).
    // It is deleted after the sequences, which use it.
    if (_coder_in)
      delete _coder;
    //if (DEBUG>0)
    //cout<<">>>>>>>>>> END Delete PrimarySequenceSet ----------"<<endl;
  }

  //Methods --------------------------------
  
  //! allows a const access to the alphabet via a reference
  const Translator &  get_translator() const{
    return *_transl;
  }
  
  //! returns the alphabet size
  short tell_alphabet_size () const{
    return _transl->tell_alphabet_size() ;
  } 

  //! returns the nber of invalid codes
  short tell_nb_inv () const{
    return (*_transl).tell_nb_inv();
  }

  //----------------------------------------
  
  //! allows a const access to ith sequence via a reference
  Sequence &  get_sequence ( int i ) const{
    return *_array_seq[i];
  }
  //! allows a const access to ith sequence via a reference
  Sequence &  operator() ( int i ) const{
    return *_array_seq[i];
  }

 //! returns the markovian order
   short tell_order() const{
	   return _order;
   }
 
  //! returns the number of sequences
  int tell_nb_sequence () const{
    return _nb_seq;
  }
  
  //! returns the total length
  virtual long tell_length ()const{
    return _total_length;
  }
   
  //! returns the length max
  long tell_length_max () const{
    return _length_max;
  }

  //! returns the length of sequence i
  long tell_length_seq( int i ) const{
    if ( (i>=_nb_seq) || (i<0) ){  // avant: (i>0)
      cout<<"PrimarySequenceSet::tell_length_seq: Out Of Sequences Index"
	  << "  i = " << i
	  <<endl; 
      return 0;
    }
    else 
      return _array_seq[i]->tell_length();
  }
   
  //! gives the name oh the ith file
  string tell_seq_name(int i) const{
    if (i>=_nb_seq){
      cout<<"PrimarySequenceSet::tell_seq_name: Out Of Sequences Index"<<endl; 
      return NULL;
    }
    else 
      return _array_seq[i]->tell_seq_name();
  }

  //! gives the name oh the ith file
  string tell_file_name( int i ) const{
    if (i>=_nb_seq){
      cout<<"PrimarySequenceSet::tell_file_name: Out Of Sequences Index"<<endl; 
      return NULL;
    }
    else 
      return _array_seq[i]->tell_file_name();
  } 

};
  
#endif /* SEQPP_SEQUENCESET_H */

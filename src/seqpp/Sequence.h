#ifndef SEQPP_SEQUENCE_H
#define SEQPP_SEQUENCE_H

#include <cstring>
#include <seqpp/Translator.h>
#include <seqpp/Coder.h>

class Sequence
{
  
  
  
protected :
  
  //! a Translator alphabet pointer
  const Translator * _transl;
  //! the number of char for a letter of the alphabet (alphabet mode)
  short _sizecode;  
  
  //! number of possible observable value
  short _nmodal;
  
   //! Order of the model
   short _order;
 //! markovian coder associated to the order of the sequence
  Coder * _coder;
  //! true if _coder is build in the class
  bool _coder_in;
  
  //! Vector of the observed datas
  long * _obs;
  
  //! length of the sequence 
  long _length;
  //! current position
  long _ipos;
  
  
  //! name of the sequence
  string _name;
  //! name of the file
  string _name_file;

  short tell_int_speed( long pos ) const{
    return _obs[pos]%_nmodal;
  }
  //! return the max length for the count 
  virtual long tell_max_count() const{
    return _length;
  }
 


  public :
 
 Sequence(){
    //cout<<"default pr.seq constr"<<endl;
    _transl=NULL;_sizecode=0;_nmodal=0;_obs=NULL;_length=0;_ipos=0;
  }

  /*! \brief Constructor from a flow ifile from a fasta file
    
  on the position of the char '>', create an object until
  the next '>' generating his name by the concatenation
  of the sentence after the char '>'.
  The flow is or eof or on a '>' at the end.
  \param ifile iftream flow
  \param order markovian order
  \param transl reference to a Translator
  \param coder reference to a Coder
  \param name_file file name corresponding to ifile
  */
  Sequence( ifstream & ifile,
	    short order,
	    const Translator & transl,
	    Coder & coder,
	    const string & name_file = "noname" );

  // Constructors-destructor -------------
  //! minimal constructor
  /*!
    \param order markovian order
    \param length default length
    \param transl reference to a Translator
  */
  Sequence( short order, long length,
	    const Translator & transl );
  
  //! Constructor from a Fasta or Genbank file containing a single sequence
  /*!
    \param  name_file file name to open
    \param order markovian order    
    \param transl reference to a Translator
  */
  Sequence(  const  string &  name_file, short order,
	     const Translator & transl );
     
  //! Copy constructor
  Sequence( const Sequence & seq );
  
  //! Deduction constructor from an order 0-sequence
  /*
    \param seq order 0-sequence
    \param order new markovian order
  */
  Sequence( const Sequence & seq, short order );

  //! Destructor
  virtual ~Sequence()
  { 
    if (DEBUG>0)
      cout<< ">>>>>>>>>> Delete Sequence" <<endl;
    
    delete[] _obs;  
    
    if (DEBUG>0)
      cout<< ">>>>>>>>>> END Delete Sequence" <<endl;
  } 
  //~Sequence();


  // Methods ----------------------

  // PrimarySequence.h

  //! allows a const access to the alphabet
  const Translator &  ref_translator() const{
    return *_transl;
  }

  //! returns the alphabet size
  short tell_alphabet_size () const{
    return _transl->tell_alphabet_size();
  }

  //! returns the nber of invalid codes in alphabet
  short tell_nb_inv () const{
    return (*_transl).tell_nb_inv();
  }

  //--------------------------------------------
  //! returns the length 
  virtual  long tell_length () const{
    return(_length);
  }
 
  //! return the sequence name
  string  tell_seq_name ( ) const{
    return _name;
  }
  //! return the file name 
  string  tell_file_name ( ) const{
    return _name_file;
  }

  //--------------------------------------------
  //! sets the current position
  void set_pos(long t){
    _ipos = t;
  }

  //! returns the current position
  long tell_pos(){
    return(_ipos);
  }
  //--------------------------------------------
  // INTERFACE//////////////////////////////////

  
  //! returns the pattern for a position
  string tell_pattern( long pos ) const{   
    return _transl->int_to_str( tell_int(pos) );
  }
  
   
  //! returns the patterns between position beg and stop
  string tell_patterns( long beg, long stop ) const;
  
   //-----------------------
  //! returns the sequence as a string
  const string strseq( ) const;
  
  //! print the sequence to file in fasta format
  void print( const string& file, ios_base::openmode mode = ios::out ) const;




  // Sequence.h



  //! Returns the int value of the token on position pos
  short tell_int(long pos) const;

  //---------------------------------------------
  //! Returns the code on position pos 
  long tell_code( long pos ) const{  
    return(_obs[pos]);
  }

  //! idem "tell_code" Returns the code on position pos 
  long & operator() ( long pos ) const{  
    return(_obs[pos]);
  }

  //! Returns the code on current position 
  long tell_code() const{
    return(_obs[_ipos]);
  }

   //! returns the markovian order
   short tell_order() const{
	   return _order;
   }
 
  // Return the complementary code on position t    
  //Beware the complexity of this calculus !*/
  //    int tell_code_compl( long pos ) const{
  // return this->code_compl( _obs[pos] );
  //  }    
  //Return the complementary code on position t    
  //Beware the complexity of this calculus !*/
  //int tell_code_compl( )const{
  //  return this->code_compl( _obs[_ipos] );
  //}
  
  
  //! Returns the coded sequence as a vector
  const long * seq( ) const{
    return _obs;
  }
  //! Returns the coded sequence as a vector
  const long * get_code( ) const{
    return _obs;
  }  
  
 
  

};

#endif /* SEQPP_SEQUENCE_H */

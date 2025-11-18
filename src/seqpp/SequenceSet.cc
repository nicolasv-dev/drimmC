#include <seqpp/SequenceSet.h>


SequenceSet::SequenceSet( const string & seq_list_file,
			  const string & alpha_file, 
			  short order, 
			  int nbseq )
{  
  if (DEBUG>0)
    cout<<">>>>>>>>>> Build SequenceSet ----------"<<endl;

  _transl = new Translator( alpha_file );


  _order = order;
  _coder = new Coder( _order, _transl->tell_alphabet_size() );
  _coder_in = true;
  _tmp_nb_seqmax = nbseq;
  _nb_seq = 0;
  _total_length = 0;
  _length_max = 0;
  char * name_file;
  //----------------------------------------------//

  // Read in a file the list of the sequence files //
  ifstream f1( seq_list_file.c_str(), ifstream::in );

  if (! f1.is_open() ) {
    cerr<<"Error sequences file "<<seq_list_file<<endl;
    exit(1);
  }

  char line[LGSTRING];
  char signe;


  f1.get(signe);
  //--------------------------------  
  if (signe == SKIPCHAR){ 
    f1.putback(signe); 
    // fasta file -------------------
    if (DEBUG>0)
      cout<<"Cas Fasta"<<endl;
    
    //''''''''''''''''''''''''''''''''''''''
    _array_seq = new Sequence* [_tmp_nb_seqmax];	
    this->read_fasta( f1, seq_list_file );
    //''''''''''''''''''''''''''''''''''''''
    //--------------------------------
  }
  else
    { 
      f1.putback(signe); 
      f1>>line;

      // if ( strncmp(line, "LOCUS",5 ) == 0 )
      // 	{
      // 	  // Genbank file -----------------
      // 	  if (DEBUG>0)
      // 	    cout<<"Cas Genbank"<<endl;
	  	  
      // 	  //''''''''''''''''''''''''''''''''''''''
      // 	  _array_seq = new Sequence* [1];
      // 	  //''''''''''''''''''''''''''''''''''''''

      // 	  this->read_genbank( f1, seq_list_file );
      // 	}
      // else
      //	{
	  //Cas Liste of files -------------
	  if (DEBUG>0)
	    cout<<"Cas Liste of files"<<endl;

	  //''''''''''''''''''''''''''''''''''''''
	  _array_seq = new Sequence* [_tmp_nb_seqmax];
	  //''''''''''''''''''''''''''''''''''''''

	  // list of sequence file
          name_file = new char[LG_FILENAME];
          strcpy(name_file, line);
	  bool stop = false;
	  while ( ( strlen(name_file) != 0 ) && (!stop) ){	    
	    if (DEBUG>0)
	      cout<<"::::::::::::from file ::::::: "<<name_file<<endl;	    
	      
	    ifstream f2(name_file, ifstream::in);
	    if ( ! f2.is_open() ) 
	      {
		cerr<<"Error sequences file "<<name_file<<endl;
		f1.close();
		exit(1);
	      }
	    // First line analysis
	    f2.get(signe);
	    if (signe == SKIPCHAR)
	      { 
		f2.putback(signe); 
		// fasta file -------------------
		if (DEBUG>0)
		  cout<<"Cas Fasta"<<endl;
		this->read_fasta( f2, name_file );
	      }
	    // else
	    //   {
	    // 	f2.putback(signe); 
	    // 	f2.getline(line,LGSTRING);
	    // 	if ( strncmp(line, "LOCUS",5 ) == 0 )
	    // 	  {
	    // 	    // Genbank file -----------------
	    // 	    if (DEBUG>0)
	    // 	      cout<<"Cas Genbank"<<endl;
	    // 	    this->read_genbank( f2,
	    // 			       name_file );
	    // 	  }
		else
		  {
		    cerr<<"Error sequences format \n";
		    f2.close();
		    f1.close();
		    exit(1);
		  }
	    // }
	    f2.close();
 	     
	    // next file, if exists
	    if (f1.eof())
	      stop = true;
	    name_file[0] = '\0';
	    f1>> name_file;

	    // }

	  delete [] name_file;	  
	  //-----------------------------//
	}
    }

  // _nbvalue =  _array_seq[0]->tell_nb_value();
  
  if (DEBUG>0){
    cout<<"---------- Number of found sequences : "<<_nb_seq<<endl;
  }

  f1.close();
  //----------------------------------------------//
  if (DEBUG>0)
    cout<<">>>>>>>>>> END Build SequenceSet ----------"<<endl;
}


SequenceSet::SequenceSet ( const string & seq_list_file,
			   short mode, const string & line2parse,
			   bool case_sensitivity,    
			   short order, 
			   int nbseq )
{  
  if (DEBUG>0)
    cout<<">>>>>>>>>> Build SequenceSet ----------"<<endl;

  _transl = new Translator( line2parse, mode, case_sensitivity );

  _order = order;
  _coder = new Coder( _order, _transl->tell_alphabet_size() );
  _coder_in = true;
  _tmp_nb_seqmax = nbseq;
  _nb_seq = 0;
  _total_length = 0;
  _length_max = 0;
  char * name_file;

  //----------------------------------------------//

  // Read in a file the list of the sequence files //
  ifstream f1;
  f1.open(seq_list_file.c_str(), ios::in);
  if (!f1) {
    cerr<<"Error sequences file "<<seq_list_file<<endl;
    exit(1);
  }

  char line[LGSTRING];
  char signe;


  f1.get(signe);
  //--------------------------------  
  if (signe == SKIPCHAR)
    { 
      f1.putback(signe); 
      // fasta file -------------------
      if (DEBUG>0)
	cout<<"Cas Fasta"<<endl;

      //''''''''''''''''''''''''''''''''''''''
      _array_seq = new Sequence* [_tmp_nb_seqmax];
      //''''''''''''''''''''''''''''''''''''''

      this->read_fasta( f1, seq_list_file );
      //--------------------------------
    }
  else
    { 
      f1.putback(signe); 
      f1>>line;
 
      // if ( strncmp(line, "LOCUS",5 ) == 0 )
      // 	{
      // 	  // Genbank file -----------------
      // 	  if (DEBUG>0)
      // 	    cout<<"Cas Genbank"<<endl;
	  	  
      // 	  //''''''''''''''''''''''''''''''''''''''
      // 	  _array_seq = new Sequence* [1];
      // 	  //''''''''''''''''''''''''''''''''''''''

      // 	  this->read_genbank( f1, seq_list_file );
      // 	}
      // else
      // 	{
	  //Cas Liste of files -------------
	  if (DEBUG>0)
	    cout<<"Cas Liste of files"<<endl;

	  //''''''''''''''''''''''''''''''''''''''
	  _array_seq = new Sequence* [_tmp_nb_seqmax];
	  //''''''''''''''''''''''''''''''''''''''

	  // list of sequence file
	  name_file = new char[LG_FILENAME];
	  strcpy(name_file, line);
	  bool stop = false;
	  while ( ( strlen(name_file) != 0 ) && (!stop) ){	    
	    if (DEBUG>0)
	      cout<<"::::::::::::from file ::::::: "<<name_file<<endl;	    
	      
	    ifstream f2(name_file, ifstream::in);
	    if ( ! f2.is_open() ) 
	      {
		cerr<<"Error sequences file \n";
		f1.close();
		exit(1);
	      }
	    // First line analysis
	    f2.get(signe);
	    if (signe == SKIPCHAR)
	      { 
		f2.putback(signe); 
		// fasta file -------------------
		if (DEBUG>0)
		  cout<<"Cas Fasta"<<endl;
		this->read_fasta( f2, name_file );
	      }
	    // else
	    //   {
	    // 	f2.putback(signe); 
	    // 	f2.getline(line,LGSTRING);
	    // 	if ( strncmp(line, "LOCUS",5 ) == 0 )
	    // 	  {
	    // 	    // Genbank file -----------------
	    // 	    if (DEBUG>0)
	    // 	      cout<<"Cas Genbank"<<endl;
	    // 	    this->read_genbank( f2,
	    // 				name_file );
	    // 	  }
		else
		  {
		    cerr<<"Error sequences format \n";
		    f2.close();
		    f1.close();
		    exit(1);
		  }
	    //  }
	    f2.close();
		
	    // next file, if exists
	    if (f1.eof())
	      stop = true;
	    name_file[0] = '\0';
	    f1>> name_file;

	    //  }

	  delete [] name_file;	  
	  //-----------------------------//
	}      
    }

  //_nbvalue =  _array_seq[0]->tell_nb_value();

  if (DEBUG>0){
    cout<<"---------- Number of found sequences : "<<_nb_seq<<endl;
  }

  f1.close();
  //----------------------------------------------//
  if (DEBUG>0)
    cout<<">>>>>>>>>> END Build SequenceSet ----------"<<endl;
}

/*
SequenceSet::SequenceSet( const SequenceSet & set ){
  cout<<"seqset copy_constr"<<endl;
}
*/


int SequenceSet::read_fasta( ifstream & f, const string & name_file )
{
  if (DEBUG>0)
    cout<<"read_fasta"<<endl;

  long i, j=_nb_seq;
  long l;
 
  while ( !f.eof() ){

    while ( (!f.eof())&&(_nb_seq<_tmp_nb_seqmax) ){
      //'''''''''''''''''''''''''''''''''''''' 
      _array_seq[_nb_seq] = new Sequence( f,
					  _order,
					  *_transl,
					  *_coder,
					  name_file );
      //''''''''''''''''''''''''''''''''''''''
      l = _array_seq[_nb_seq]->tell_length();
      _total_length += l;
      if (l>_length_max)
	{_length_max=l;}
      _nb_seq++;
    }
    
    if (!f.eof()){
      //cout<<"Reallocation"<<endl;
      _tmp_nb_seqmax += BUFFERSEQ;
      Sequence ** tmparray_seq = new Sequence* [_tmp_nb_seqmax];
      for (i=0; i<_nb_seq; i++)
	tmparray_seq[i] = _array_seq[i];
      delete[] _array_seq;
      _array_seq = tmparray_seq;
    }
    
  }

  if (DEBUG>0)
    cout<<"Fin read_fasta"<<endl;

  return (_nb_seq-j);
}


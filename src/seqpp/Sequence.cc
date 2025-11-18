#include <seqpp/Sequence.h>


Sequence::Sequence( short order, long length,
		    const Translator & transl )
{
  if (DEBUG>0)
    cout<<"Creation of a generic Sequence "<<endl;

  long uj;

  //-----------------------------
  _transl = &transl;
  _nmodal = (*_transl).tell_alphabet_size();
  _sizecode = (*_transl).tell_alphabet_mode();
  
  _order = order;
  _coder = new Coder( _order, _nmodal );
  _coder_in = true;
  //_nbvalue = _coder->tell_nbvalue();

  //-----------------------------
  _name ="noname";
  _name_file ="nonamefile";

  _length = length;
  _ipos = 0;
  _obs = new long[_length];
  for(uj=0 ; uj<_length ; uj++)
   {
     _obs[uj] = 0;
   }
  //-----------------------------

  if (DEBUG>0)
    cout<<"End creation of a generic Sequence "<<endl;
}

Sequence::Sequence(  const string & name_file, short order,
		     const Translator & transl )
{
  if (DEBUG>0)
    cout<<"Creation of an Sequence from a file "<<endl;

  ifstream ifile( name_file.c_str() );

  char line[LGSTRING];
  long i,lg;
  long ibloc;
  char c;
  bool end = false;
  bool begin = false;
  bool read;
  long codpattern = 0;
  long length = 0;
  long **observ = NULL; /* observation for order=0 */
  long **temp;
 
  short sj;
  long uj;
  
  //-----------------------------
  _transl = &transl;
  _nmodal = (*_transl).tell_alphabet_size();
  _sizecode = (*_transl).tell_alphabet_mode();
  
  _order = order;
  _coder = new Coder( _order, _nmodal );
  _coder_in = true;
  //_nbvalue = _coder->tell_nbvalue();

  //----------------------------- 
  _name_file = name_file;
  _ipos = 0;
  //-----------------------------

  char * pattern = new char[_sizecode+1];

  if ( ! ifile.good() ) 
    {
      cerr << "Invalid sequence file, "
	   << "or name too long (> LG_FILENAME) : \"" << name_file <<"\"" << endl;
      exit(1);
    }
 
  /*kind of file : FASTA or GenBank ?*/
  for (i=0; i<5; i++)
    {
      if (ifile.eof())
	{
	  cerr << "sequence without title (FASTA) or without LOCUS (GenBank)?" << endl ;
	  exit(1);
	} 
      ifile.get (line[i]);
    } 

  if ( strncmp(line, "LOCUS",5 ) == 0 )
    { 

     /* going to the beginning of the sequence */
      ifile.getline(line,LGSTRING);
      // erase DEFINITION
      _name.insert( 0, line+12 );
      while ((begin == false) && (ifile.eof () == 0))
	{
	  ifile.getline(line,LGSTRING);
	  if (ifile.eof())
	    {
	      cerr << "sequence (GenBank) without ORIGIN ?" << endl ;
	      exit(1);
	    } 

	  if ( strncmp(line, "ORIGIN",6 ) == 0 )
	    {
	      begin = true ;
	    /* if something follows ORIGIN put it on the same line */
	      lg = ifile.gcount();
	      
	      if ((lg-7)>0)
		{
		  for (i=(lg-1); i>7; i--)
		    {
		      if (isalpha(line[i]))
			{
			  ifile.putback(line[i]);
			}
		    } 
		} 
	    }
	} 
    } 
/*end of GenBank case*/
  else
   {
/* ............. format FASTA .......................................... */
    /*putback the char used for GenBank */
    for (i=4 ; i >=0; i--)
      ifile.putback(line[i]);

    ifile.get (c) ;
    if (c == SKIPCHAR)
      {
       ifile.putback(c);
       ifile.getline(line,LGSTRING);
      _name.insert( 0, line+1 );
       begin = true;
      }

    else
      {
	cerr << SKIPCHAR<<" expected" << endl ;
       exit(1);
      }
   }
/*end of Fasta case*/

  if(begin == false)
   {
     cerr << "beginning of the sequence expected" << endl ;
     exit(1);
   }
  else
   {     
     while ((ifile.eof () == 0) && (end == false))
       {
	 i = 0;
	 while ( (ifile.good()) && (i<_sizecode) && (end == false)){  
	   read = false ;
	   if ( ifile>>c ){
	     if(c == '/'){
	       // slash = true;
	       ifile.get(c);
	       if(c == '/') end = true;
	       else{
		 read = true;
		 pattern[i++] = '/';
		 ifile.putback(c);
	       }
	     }		  
	     else{
	       read = true;
	       pattern[i++] = c;
	     }	     
	   }
	 }
	 
	 pattern[_sizecode] = '\0';
	 if ( (read == true) && (i==_sizecode) )
	  {	    
	    codpattern = (*_transl).char_to_int(pattern);
	    if (codpattern == -1)
	      cerr<<"Invalid pattern : "<<pattern<<endl;
	    
	    if(length%LGBLOC == 0)
	      {
		if(length/LGBLOC == 0) 
		  {
		    observ = new long*[length/LGBLOC + 1];
		  }
		else
		  {
		    temp = new long*[length/LGBLOC + 1];
		    for(ibloc = 0 ; ibloc < (length/LGBLOC) ; ibloc++)
		      {
			temp[ibloc] = observ[ibloc];
		      }
		    delete [] observ;
		    observ = temp;
		  }
		observ[length/LGBLOC] = new long[LGBLOC];
	      }
	    observ[length/LGBLOC][length%LGBLOC] = codpattern;
	    length++;
	  }	 
       }
   }
  
  ifile.close();

 _obs = new long[length];
 _length = length;

  _coder->clear();
 if (order == 0){
   for(uj=0 ; uj<length ; uj++){
     _obs[uj] = observ[uj/LGBLOC][uj%LGBLOC];
   }
 }
 else{
   long tmp;
   short min = order;
   if ( length<=order )
     min = length-1;
   for(sj=0 ; sj<=min ; sj++){
     tmp = observ[sj/LGBLOC][sj%LGBLOC];
     if (tmp<0){
       _obs[sj] = tmp;
       _coder->clear(); 
     }
     else{
       _coder->push_back( tmp ); 
       _obs[sj] = _coder->_code;
     }   
   }
   for(uj=order + 1 ; uj<length ; uj++){
     tmp = observ[uj/LGBLOC][uj%LGBLOC]; 
     if (tmp<0){
       _obs[uj] = tmp;
       _coder->clear(); 
     }
     else{
       // useful test when previous invalid
       if (_coder->length() == order+1)
	 _coder->erase_front();
       _coder->push_back( tmp );
       _obs[uj] = _coder->_code;
     }
    //cout<<uj<<" "<<_obs[uj]<<endl;
   }
 }

 long stp = _length/LGBLOC;
 if (_length%LGBLOC != 0)
   stp++;
 for(ibloc = 0 ; ibloc < stp; ibloc++)
   {
     delete [] observ[ibloc];
   }
 delete[] observ;
 
 delete[] pattern;

 if (DEBUG>0)
   cout<<" END Creation of an Sequence from a file "<<endl;

}



Sequence::Sequence( ifstream & ifile,
		    short order,
		    const Translator & transl,
		    Coder & coder,
		    const string & name_file )
{
  if (DEBUG>0)
    cout<<"Creation of an Sequence from a flow"<<endl;

  char line[LGSTRING];
  long i,lg;
  long ibloc;
  char c;
  bool end = false;
  bool begin = false;
  bool read;
  int codpattern = 0;
  long length = 0;
  long **observ = NULL; // observation for order=0 
  long **temp;

  short sj;
  long  uj;

  //-----------------------------
  _transl = &transl;
  _nmodal = (*_transl).tell_alphabet_size();
  _sizecode = (*_transl).tell_alphabet_mode();
  
  _order = order;
  _coder = &coder;
  _coder_in = false;
  
  //_nbvalue = _coder->tell_nbvalue();

  //----------------------------- 
  _name_file = name_file;
  _ipos = 0;
  //-----------------------------

  char * pattern = new char[_sizecode+1];

  c = ifile.peek();
  // GENBANK -----------------------------------------------
  if ( c != SKIPCHAR )
    {    
      // going to the beginning of the sequence
      
      ifile.getline(line,LGSTRING);
      // erase DEFINITION
      _name.insert( 0, line+12 );
      while ((begin == false) && (ifile.eof () == 0))
	{
	  ifile.getline(line,LGSTRING);
	  if (ifile.eof())
	    {
	      cerr << "sequence (GenBank) without ORIGIN ?" << endl ;
	      exit(1);
	    } 
	  
	  if ( strncmp(line, "ORIGIN",6 ) == 0 )
	    {
	      begin = true ;
	      // if something follows ORIGIN put it on the same line
	      lg = ifile.gcount();
	      
	      if ((lg-7)>0)
		{
		  for (i=(lg-1); i>7; i--)
		    {
		      if (isalpha(line[i]))
			{
			  ifile.putback(line[i]);
			}
		    } 
		} 
	    }
	} 

      if(begin == false)
	{
	  cerr << "beginning of the sequence expected" << endl ;
	  exit(1);
	}
      else
	{
	  while ((ifile.eof () == 0) && (end == false))
	    {
	      i = 0;
	      while ( (ifile.good()) && (i<_sizecode) && (end == false)){  
		read = false ;		
		if (ifile >> c){
		  if ( (!isdigit(c))&&(!isspace(c)) ){
		    if(c == '/'){
		      //slash = true;
		      ifile.get(c);
		      if(c == '/') end = true;
		      else{
			read = true;
			pattern[i++] = '/';
			ifile.putback(c);
		      }
		    }
		    else{
		      read = true;
		      pattern[i++] = c;
		    }
		  }
		}
	      }
	      pattern[_sizecode] = '\0';

	      if ( (read == true) && (i==_sizecode) )
		{
		  codpattern = (*_transl).char_to_int(pattern);
		  if (codpattern == -1)
		    cerr<<"Invalid pattern : "<<pattern<<endl;
	    
		  if(length%LGBLOC == 0)
		    {
		      if(length/LGBLOC == 0) 
			{
			  observ = new long*[length/LGBLOC + 1];
			}
		      else
			{
			  temp = new long*[length/LGBLOC + 1];
			  for(ibloc = 0 ; ibloc < (length/LGBLOC) ; ibloc++)
			    {
			      temp[ibloc] = observ[ibloc];
			    }
			  delete [] observ;
			  observ = temp;
			}
		      observ[length/LGBLOC] = new long[LGBLOC];
		    }
		  observ[length/LGBLOC][length%LGBLOC] = codpattern;
		  length++;
		}	 
	    }	  
	}          
    }

  else
    {
      // FASTA -----------------------------------------------

      // Parsing of the first line
      ifile.getline(line,LGSTRING);
      _name.insert( 0, line +1 );
      // ............. format FASTA .......................................... //
      
      while ((ifile.eof () == 0) && (end == false))
	{
	  i = 0;
	  while ( (ifile.good()) && (i<_sizecode) && (end == false) ){ 
	    if ( ifile>>c ){
	      if(c == SKIPCHAR){
		end = true;
		ifile.putback(c);
	      }		
	      else{
		pattern[i++] = c;
	      }
	    }
	  }
	  
	  pattern[_sizecode] = '\0';
	  if ( (end == false) && (i==_sizecode) )
	    {
	      codpattern = (*_transl).char_to_int(pattern);
	    
	      if(length%LGBLOC == 0)
		{
		  if(length/LGBLOC == 0) 
		    {
		      observ = new long*[length/LGBLOC + 1];
		    }
		  else
		    {
		      temp = new long*[length/LGBLOC + 1];
		      for(ibloc = 0 ; ibloc < (length/LGBLOC) ; ibloc++)
			{
			  temp[ibloc] = observ[ibloc];
			}
		      delete [] observ;
		      observ = temp;
		    }
		  observ[length/LGBLOC] = new long[LGBLOC];
		}
	      observ[length/LGBLOC][length%LGBLOC] = codpattern;
	      length++;
	    }	 
	}     
    }
  
  _obs = new long[length];
  _length = length;

  _coder->clear();
  if (order == 0){
    for(uj=0 ; uj<length ; uj++){
      _obs[uj] = observ[uj/LGBLOC][uj%LGBLOC];
    }
  }
  else{
   long tmp;
   short min = order;
   if ( length<=order )
     min = length-1;
   for(sj=0 ; sj<=min ; sj++){
     tmp = observ[sj/LGBLOC][sj%LGBLOC];
     if (tmp<0){
       _obs[sj] = tmp;
       _coder->clear(); 
     }
     else{
       _coder->push_back( tmp ); 
       _obs[sj] = _coder->_code;
     }   
   }
   for(uj=order + 1 ; uj<length ; uj++){
     tmp = observ[uj/LGBLOC][uj%LGBLOC]; 
     if (tmp<0){
       _obs[uj] = tmp;
       _coder->clear(); 
     }
     else{
       // useful test when previous invalid
       if (_coder->length() == order+1)
	 _coder->erase_front();
       _coder->push_back( tmp );
       _obs[uj] = _coder->_code;
     }
     //cout<<uj<<" "<<_obs[uj]<<endl;
   }
 }
  
  long stp = _length/LGBLOC;
 if (_length%LGBLOC != 0)
   stp++;
  for(ibloc = 0 ; ibloc < stp; ibloc++)
    {
      delete [] observ[ibloc];
    }
  delete[] observ;
  
  delete[] pattern;

  if (DEBUG>0)
    cout<<"Fin Creation Sequence"<<endl;
}

Sequence::Sequence( const Sequence & seq )
{
  if (DEBUG>0)
    cout<<"Copy Creation of an Sequence from a Sequence"<<endl;

  long uj;
 
  //-----------------------------
  _transl = seq._transl;
  _sizecode = seq._sizecode;

  //-----------------------------
  _order = seq._order;
  //_nbvalue = seq._nbvalue;
  _coder = new Coder( *(seq._coder) );
  _coder_in = true;

  //-----------------------------
  _nmodal = seq._nmodal;   
  _name = seq._name;
  _name_file = seq._name_file;
  _length = seq._length;
  _ipos = seq._ipos;
  _obs = new long[_length];
  
  for(uj=0 ; uj<_length ; uj++){
      _obs[uj] = seq._obs[uj];
    }

  //-----------------------------
  if (DEBUG>0)
    cout<<"END Copy Creation of an Sequence from a Sequence"<<endl;
}
	

Sequence::Sequence( const Sequence & seq, short order )
{
  if (DEBUG>0)
    cout<<"Creation of an Sequence from another Sequence"<<endl;
  
  if( seq._order != 0) 
    {
      cerr << "Invalid order for seq, order 0 expected for seq instead of :"
	   << seq._order
	   << endl;
      exit(1);
    }
  long uj;
  short sj;
 
  //-----------------------------
  _transl = seq._transl;
  _sizecode = seq._sizecode;

  //-----------------------------
  _nmodal = seq._nmodal;   
  _order = order;
  _coder = new Coder( _order, _nmodal );
  _coder_in = true;

  //_nbvalue = _coder->tell_nbvalue();
  
  //-----------------------------
  _name = seq._name;
  _name_file = seq._name_file;
  _length = seq._length;
  _ipos = seq._ipos;
  _obs = new long[_length];

  _coder->clear();
  if (order == 0){
    for(uj=0; uj<_length ; uj++)
      //_obs[sj] = seq.tell_int( uj );
      _obs[uj] = seq.tell_int( uj );
 }
  else{
   long tmp;
   short min = order;
   if ( _length<=order )
     min = _length-1;
   for(sj=0 ; sj<=min ; sj++){
     tmp = seq.tell_int( sj );
     if (tmp<0){
       _obs[sj] = tmp;
       _coder->clear(); 
     }
     else{
       _coder->push_back( tmp ); 
       _obs[sj] = _coder->_code;
     }   
   }
   for(uj=order + 1 ; uj<_length ; uj++){
     tmp = seq.tell_int( uj ); 
     if (tmp<0){
       _obs[uj] = tmp;
       _coder->clear(); 
     }
     else{
       // useful test when previous invalid
       if (_coder->length() == order+1)
	 _coder->erase_front();
       _coder->push_back( tmp );
       _obs[uj] = _coder->_code;
     }
     //cout<<uj<<" "<<_obs[uj]<<endl;
   }
  }

  //-----------------------------
  if (DEBUG>0)
    cout<<"END Creation of an Sequence from a 0-Sequence"<<endl;
}
	
short Sequence::tell_int(long pos) const
{
  if (pos >= _length){
    cerr << "Error reading Sequence : bad index for requested position "
	 <<pos
	 << endl;
    return (-1);
  }
  else{
    return _obs[pos]%_nmodal;
  }
}





const string Sequence::strseq( ) const{
  long i;
  string seq;
  for (i=0; i<_length; i++)
    seq += _transl->int_to_str( tell_int_speed( i ) );
  return seq;
}
  
  
string Sequence::tell_patterns( long beg, long stop ) const
{
  if ( ( beg>stop )||(beg<0)||(stop>=_length) ){
    cerr << "Error reading BPrimarySequence : bad index for requested subsequence"
	 << endl;
    return "";
  }
  else{ 
    long  i;
    string s="";
    for (i=beg; i<=stop; i++){    
      s += _transl->int_to_str( tell_int_speed( i ) );
    }
    return s;
  }
}



void Sequence::print( const string& file, ios_base::openmode mode ) const
{
  ofstream of( file.c_str(), mode );
  of<<"> "<<_name<<endl;
  int bing =0;
  long i;
  for (i=0; i<_length; i++){
    if (bing == 80){
      of<<endl;
      bing = 0;
    }
    of<<_transl->int_to_str( tell_int_speed( i ) );
    bing++;
  }
  of<<endl;
}

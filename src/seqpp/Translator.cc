#include <seqpp/Translator.h>

Translator::Translator ( const string & alpha_file )
{ 
  if (DEBUG>0)
    cout<<">>>>>>>>>> Build Translator ----------"<<endl;

  short inv_mode, j;
  char * nada;
  bool status_compl = false, first = true;
  map<string, short> Cs2i;


  _alphabet_size = 0;
  _alphabet_mode = 0;
  _nb_inv = 1;

  ifstream f1( alpha_file.c_str() );
  if ( !f1.good() ){
    cerr<<"Translator: File opening pbm: \""
        <<alpha_file<<"\""<<endl;
    exit(1);
  }
  

  // space allocation--------
  short nbtot;
  short ni = this->file2nbinv( f1, nbtot );
  f1.close();
  _i2s = new string[ nbtot ];
  _i2lab = new string[ nbtot ];
  _i2s += ni;
  _i2lab += ni;
  //-------------------------

  ifstream f( alpha_file.c_str() );
  if ( !f.good() ){
    cerr<<"Translator: File opening pbm: \""
        <<alpha_file<<"\""<<endl;
    exit(1);
  }

  char *line = new char[LGSTRING];
  char * pch;
  nada = new char[LGSTRING];
  while ( f.good () ){   
    // Remise à zéro de la line
    for (j = 0; j <LGSTRING; j++){
      line[j] = '\000';
    }
    status_compl = false;
    f.getline (line,LGSTRING);
      
    // parsing line
    pch = strtok (line," ");
    if (pch != NULL){
      if (pch[0] != COMCHAR){
	if (pch[0] == INVCHAR){//----------------------------------
	  if ( first ){
	    cout<<"Invalid caract case not on top !"<<endl;
	    exit(1);
	  }
	  _nb_inv++;
	  pch = strtok (NULL, " ,.");

	  // Can be either a char or a mode-word 
	  inv_mode = strlen(pch);
	
	  while (pch != NULL){
	    if (pch[0] == COMCHAR)
	      pch = NULL;
	    else if ( strncmp( pch, LABPATT, strlen(LABPATT) ) == 0 ){
	      pch = strtok (NULL, " ,.");
	      if (pch == NULL){
		cerr<<"Read alphabet-file failed... perhaps you forgot spaces..."<<endl;
		exit(1);
	      }
	      _i2lab[-_nb_inv] = (string)pch; 
	      pch = strtok (NULL, " ,.");
	    } 	    
	    else{    
	      if (inv_mode == _alphabet_mode){
		_INVs2i[pch] = -_nb_inv;
		_i2s[-_nb_inv] = (string)pch;
	      }
	      else if (inv_mode == 1){
		_INVc2i[pch[0]] = -_nb_inv;
		short b = _alphabet_mode/2;
		for (short k=0; k<b; k++)
		  nada[k] = ' ';
		nada[b] = pch[0];
		for (short k=b+1; k<_alphabet_mode; k++)
		  nada[k] = ' ';
		nada[_alphabet_mode] = '\0';
		_i2s[-_nb_inv] = (string)nada;
	      }
	      else{
		cout<<"Bad size of invalid pattern : must be "
		    <<_alphabet_mode<<" or 1."<<endl;
		exit(1);
	      }	
	      pch = strtok (NULL, " ,.");
	    }	
	  }   
	}
	else{//---------------------------------------------
	  if ( first ){
	    _alphabet_mode = strlen(pch);
	    first = false;
	  }
	  else 
	    if ( _alphabet_mode != (short)strlen(pch)){
	      cerr<<"Bad alphabet (size of terms) !"<<endl;
	      exit(1);
	    }
	  _i2s[_alphabet_size] = (string)pch;	
	
	  while (pch != NULL){
	    if (pch[0] == COMCHAR)
	      pch = NULL;
	    else if ( strncmp( pch, LABPATT, strlen(LABPATT) ) == 0 ){
	      _label_ok = true;
	      pch = strtok (NULL, " ,.");
	      if (pch == NULL){
		cerr<<"Read alphabet-file failed... perhaps you forgot spaces..."<<endl;
		exit(1);
	      }
	      _i2lab[_alphabet_size] = (string)pch;
	      pch = strtok (NULL, " ,.");
	    } 	    
	    else{
	      if (pch[0]==':'){
		status_compl = true;
		_complementary_ok = true;
	      }
	      else{
		if (status_compl == false)
		  _s2i[pch] = _alphabet_size;
		else
		  Cs2i[pch] = _alphabet_size;
	      }
	      pch = strtok (NULL, " ,.");
	    }
	  }      
	  _alphabet_size ++;
	}
      }
    }
  }

  delete [] nada;
  delete [] line;
  delete pch;
  f.close();

  _tmp = new char[_alphabet_mode+1];
  for (j=0; j<_alphabet_mode; j++)
    _tmp[j]=' ';
  _tmp[_alphabet_mode] = '\0';
  
  _i2s[-1] = _tmp;
  _i2lab[-1] = LABINV;


  _Ci2i = new short[_alphabet_size + _nb_inv];
  _Ci2i += _nb_inv;
  for (short i=-_nb_inv; i<0; i++)
    _Ci2i[i] = i;

  for (short i=0; i<_alphabet_size; i++){
    _iter_si = Cs2i.find( _i2s[i] );    
    if ( _iter_si != Cs2i.end() )
      _Ci2i[i] = _iter_si->second;
    else
      _Ci2i[i] = -1;
  } 
  
  if (DEBUG>1){
    cout<<"Inva"<<endl;
    for (_iter_si = _INVs2i.begin();
	 _iter_si!=_INVs2i.end();++_iter_si) 
      {  
	cout<<_iter_si->first<<" est associé à "
	    <<_iter_si->second<<endl;
      }

    for (_iter_ci = _INVc2i.begin();
	 _iter_ci!=_INVc2i.end();++_iter_ci) 
      {  
	cout<<_iter_ci->first<<" est associé à "
	    <<_iter_ci->second<<endl;
      }


    for (short i=-_nb_inv; i<_alphabet_size; i++)
      cout<<"compl de "<<i<<" "<<_Ci2i[i]<<endl;
 
    cout<<"Alphabet"<<endl;
    for (_iter_si = _s2i.begin();
	 _iter_si!=_s2i.end();++_iter_si) 
      {  
	cout<<_iter_si->first<<" est associé à "
	    <<_iter_si->second<<endl;
      }


    cout<<"Complémentaire"<<endl;
    for (_iter_si = Cs2i.begin();
	 _iter_si!=Cs2i.end();++_iter_si) 
      {  
	cout<<_iter_si->first<<" est associé à "
	    <<_iter_si->second<<endl;
      }


    cout<<"Nombre"<<endl;
    for (short i=-_nb_inv; i<_alphabet_size; i++)
      cout<<i<<" est associé à "
	  <<_i2s[i]<<endl;

    cout<<"Label"<<endl;
    for (short i=-_nb_inv; i<_alphabet_size; i++)
      cout<<i<<" est associé à "
	  <<_i2lab[i]<<endl;
  }

  if (DEBUG>0)
    cout<<">>>>>>>>>> END Build Translator ----------"<<endl;
}


Translator::Translator ( const string & line2parse, short mode,
			 bool case_sensivity )
{ 
  if (DEBUG>0)
    cout<<">>>>>>>>>> Build Translator ----------"<<endl;

  short j, num = 0, code =0;

  _alphabet_mode = mode;
  _nb_inv = 1;
  _tmp = new char[_alphabet_mode+1];
  for (j=0; j<_alphabet_mode; j++)
    _tmp[j]=' ';
  _tmp[_alphabet_mode] = '\0';

  char * tmp2;
  if (! case_sensivity ){ 
    tmp2 = new char[_alphabet_mode+1];
    for (j=0; j<_alphabet_mode; j++)
      tmp2[j]=' ';
    tmp2[_alphabet_mode] = '\0';
  }
  
  _label_ok = false;
  
  // space allocation--------
  short nbtot =_nb_inv + this->line2nbtoken( line2parse ), ascii;
  _i2s = new string[ nbtot ];
  _i2lab = new string[ nbtot ];
  _i2s += _nb_inv;
  _i2lab += _nb_inv;
  //-------------------------

  //-----------------------------//
  _tmp[0] = line2parse[num++];
  bool stop = false;
  while ( !stop ){ 
    for (short i=1; i<mode; i++)
      if ( (line2parse[num] != '\0')&&(line2parse[num] != ':') )
	_tmp[i] = line2parse[num++];
      else{
	cerr<<"Bad Translator expression"<<endl;
	exit(1);
      }
    _i2s[code] = (string)_tmp;

    // case sensivity
    if (! case_sensivity ){ 
      for (j=0; j<_alphabet_mode; j++){
	ascii = (int)_tmp[j];
	// upper case _tmp
	// lower case tmp2
	if ( (ascii>60)&&(ascii<91) ){// lower case read
	  tmp2[j] = (char)( ascii+32 );
	}
	else if ( (ascii>96)&&(ascii<123) ){// upper case read
	  tmp2[j] = _tmp[j];
	  _tmp[j] = (char)( ascii-32 );
	}
	else 
	  tmp2[j] = _tmp[j];
      }
    _s2i[tmp2] = code;
    //cout<<"lower case: "<<tmp2<<" ";
    }//_____________

    //cout<<"upper case: "<<_tmp<<endl;
    _s2i[_tmp] = code++;

    if ( (line2parse[num] != '\0')&&(line2parse[num] != ':') )
      _tmp[0] = line2parse[num++];
    else
      stop = true;
  }
  //____________________________//

  _alphabet_size = num/mode;
  if (DEBUG>1)    
    cout<<"_alphabet_size : "<<_alphabet_size<<endl;

  _Ci2i = new short[_alphabet_size + _nb_inv];
  _Ci2i++;
  _Ci2i[-1] = -1;
  for (short i=-_nb_inv; i<_alphabet_size; i++){
    _Ci2i[i] = -1; 
    _i2lab[i] = _i2s[i];
  }
    
  //-----------------------------//
  code = 0;
  if ( line2parse[num] == ':'){
    num++;
    _tmp[0] = line2parse[num++];
    stop = false;
    while( !stop ){
      for (short i=1; i<mode; i++)
	if (line2parse[num] != '\0')
	  _tmp[i] = line2parse[num++];
	else{
	  cerr<<"Bad Translator expression"<<endl;
	  exit(1);
	}
      
      _iter_si = _s2i.find(_tmp);
      if ( _iter_si != _s2i.end() )
	_Ci2i[_iter_si->second] = code++;    
      
      if (line2parse[num] != '\0')
	_tmp[0] = line2parse[num++];
      else
	stop = true;
    }
    _complementary_ok = true;
  }
  //____________________________//
  
  if (DEBUG>1){
    cout<<"Inva"<<endl;
    for (_iter_si = _INVs2i.begin();
	 _iter_si!=_INVs2i.end();++_iter_si) 
      {  
	cout<<_iter_si->first<<" est associé à "
	    <<_iter_si->second<<endl;
      }

    for (_iter_ci = _INVc2i.begin();
	 _iter_ci!=_INVc2i.end();++_iter_ci) 
      {  
	cout<<_iter_ci->first<<" est associé à "
	    <<_iter_ci->second<<endl;
      }


    for (short i=-_nb_inv; i<_alphabet_size; i++)
      cout<<"compl de "<<i<<" "<<_Ci2i[i]<<endl;
 
    cout<<"Alphabet"<<endl;
    for (_iter_si = _s2i.begin();
	 _iter_si!=_s2i.end();++_iter_si) 
      {  
	cout<<_iter_si->first<<" est associé à "
	    <<_iter_si->second<<endl;
      }


    cout<<"Nombre"<<endl;
    for (short i=-_nb_inv; i<_alphabet_size; i++)
      cout<<i<<" est associé à "
	  <<_i2s[i]<<endl;
  }

  if (DEBUG>0)
    cout<<">>>>>>>>>> END Build Translator ----------"<<endl;
}


Translator::Translator( const Translator & t )
{
  if (DEBUG>0)
    cout<<">>>>>>>>>> Copy Build Translator ----------"<<endl;
  _s2i = t._s2i;
  _INVs2i = t._INVs2i;
  _INVc2i = t._INVc2i;

  _alphabet_size = t._alphabet_size;
  _alphabet_mode = t._alphabet_mode;
  _nb_inv = t._nb_inv;
  _complementary_ok = t._complementary_ok;

  _tmp = new char[_alphabet_mode+1];
  _i2s = new string[_alphabet_size + _nb_inv];
  _i2lab = new string[_alphabet_size + _nb_inv];  
  _Ci2i = new short[_alphabet_size + _nb_inv];
  _i2s += _nb_inv;
  _i2lab += _nb_inv;
  _Ci2i += _nb_inv;
  for (short i=-_nb_inv; i<_alphabet_size; i++){
    _i2s[i] =  t._i2s[i];
    _i2lab[i] =  t._i2lab[i];
    _Ci2i[i] =  t._Ci2i[i];
  } 
  if (DEBUG>0)
    cout<<">>>>>>>>>> END Copy Build Translator ----------"<<endl; 
}

Translator::~Translator ()
{
  if (DEBUG>0)
    cout<<">>>>>>>>>> Delete Translator ----------"<<endl;
  _i2s -= _nb_inv;
  _i2lab -= _nb_inv;
  _Ci2i -= _nb_inv;

  delete [] _i2s;
  delete [] _i2lab;
  delete [] _Ci2i;

  delete [] _tmp;
  if (DEBUG>0)
    cout<<">>>>>>>>>> END Delete Translator ----------"<<endl;
}

short Translator::file2nbinv( ifstream &f, short & nbtot )
{
  char line[LGSTRING];
  char * pch;
  short nb = 1;
  nbtot = 1;
  while ( f.good() ){
    f.getline( line, LGSTRING );
    pch = strtok (line, " ,.");
    if ( pch != NULL ){
      nbtot++;
      if ( line[0] == INVCHAR )
	nb++;
    }
  }
  //f.seekg( 0, ifstream::beg );
  return nb;
}

short Translator::line2nbtoken( const string & line2parse )
{
  short num = 0;
  while ((line2parse[num] != '\0')&&(line2parse[num] != ':'))
    num++;
  return num/_alphabet_mode;
}

short int Translator::char_to_int( const char * source ) const
{
  for (short i=0; i<_alphabet_mode; i++){
    if (source[i]!='\0'){
      _tmp[i] = source[i];
    }
    else 
    return (-1);
  }
  _tmp[_alphabet_mode] = '\0';

  short inv = isInvalid(_tmp);

  if (inv<0){
    return inv;
  }
  else{    
    const_cast< Translator* >( this )->_iter_si = _s2i.find(_tmp);
    if  (_iter_si != _s2i.end() )
      return _iter_si->second;
    else
      return (-1);
  }  
}

short int Translator::str_to_int( const string & source ) const
{
  if ( (short)source.size() != _alphabet_mode )
    return (-1);

  short inv = isInvalid( source );

  if (inv<0){
    return inv;
  }
  else{    
    const_cast< Translator* >( this )->_iter_si = _s2i.find(source);
    if  (_iter_si != _s2i.end() )
      return _iter_si->second;
    else
      return (-1);
  }  
}


short int Translator::complementary_char_to_int( const char * source ) const
{
  return _Ci2i[char_to_int(source)];
}

short int Translator::complementary_str_to_int( const string& source ) const
{
  return _Ci2i[str_to_int(source)];
}


void Translator::int_to_char( char * dest, short source ) const
{
  if ( (source<_alphabet_size) && (source>=-_nb_inv) ){   
    for (short i=0; i<_alphabet_mode; i++)
      dest[i] = (_i2s[source])[i];	
      dest[_alphabet_mode] = '\0';
  }
  else{
    for (short i=0; i<_alphabet_mode; i++)
      dest[i]=' ';
    dest[_alphabet_mode]='\0';
  }
}

string Translator::int_to_str( short source ) const
{ 
  if ( (source<_alphabet_size) && (source>=-_nb_inv) )
    return _i2s[source];
  else{
    string s;
    for (short i=0; i<_alphabet_mode; i++)
      s[i]=' ';
    s[_alphabet_mode]='\0';
    return s;
  }
}

string Translator::complementary_strw( const string& wordsource) const
{
  register short i;
  int sz = wordsource.size() / _alphabet_mode;
  string dest;
  
  for ( i=0; i<sz; i++ )
    dest = complementary_str( wordsource.substr(i*_alphabet_mode, _alphabet_mode) )
      +dest;
  return dest;
}
 

void Translator::vect_to_word( char * worddest,
				 const short * vectsource,
				 short sizeword ) const
{
  register short i;
  
  for ( i=0; i<sizeword; i++ )
    int_to_char( worddest+i*_alphabet_mode,
		 vectsource[i] );     
} 
void Translator::vect_to_word( char * worddest,
		     const vector<short>& vectsource ) const
{
  register short i;
  int sz = vectsource.size();
  for ( i=0; i<sz; i++ )
    int_to_char( worddest+i*_alphabet_mode,
		 vectsource[i] );    
}

string Translator::vect_to_strw(  const short * vectsource,
				   short sizeword ) const
{
  register short i;
  string s="";
  
  for ( i=0; i<sizeword; i++ )
    s += int_to_str( vectsource[i] );    
  return s;
}

string Translator::vect_to_strw( const vector<short>& vectsource ) const
{
  register short i;
  string s="";
  int sz = vectsource.size();
  for ( i=0; i<sz; i++ )
    s += int_to_str( vectsource[i] );    
  return s;
}

void Translator::word_to_vect( short * vectdest,
				 const char * wordsource,
				 short sizeword ) const
{  
  register short i;
  
  for ( i=0; i<sizeword; i++ )
    vectdest[i] = char_to_int( wordsource+i*_alphabet_mode );
}

void Translator::word_to_vect( vector<short>& vectdest,
				 const char * wordsource ) const
{
  register short i = 0;
  
  const char * snif = wordsource;
  while ( *snif != '\0' ){
    vectdest[i] = char_to_int( snif );
    snif = wordsource+(++i)*_alphabet_mode;
  }        
}

void Translator::strw_to_vect( vector<short>& vectdest,
				const string& wordsource ) const
{  
  register short i;
  int sz = wordsource.size() / _alphabet_mode;
  
  for ( i=0; i<sz; i++ )
    vectdest[i] = str_to_int
      ( wordsource.substr( i*_alphabet_mode, _alphabet_mode ) );
}



long Translator::word_to_coded_int( const char * wordsource, int & l ) const
{
  long tmpcode, code=0;
  l = 0;
  
  tmpcode = char_to_int( wordsource);
  if ( tmpcode>=0 )
    while ( tmpcode>=0 ){  
      l ++;
      code = code*_alphabet_size+tmpcode;
      tmpcode = char_to_int( wordsource + l*_alphabet_mode );  
    }
  else 
      return -1;

//   tmpcode = char_to_int( wordsource);
//   if ( tmpcode>=0 )
//     while ( tmpcode>=0 ){  
//       l ++;
//       code += tmpcode;
//       pow *= _alphabet_size;
//       tmpcode = pow * char_to_int( wordsource + l*_alphabet_mode );  
//     }
//   else 
//       return -1;

  return code;
}

long Translator::strw_to_coded_int( const string& wordsource ) const
{
  long tmpcode, code=0;
  int l = 0;
  string codeS;
  
  codeS = wordsource.substr(0, _alphabet_mode);
  tmpcode = str_to_int( codeS );
  if ( tmpcode>=0 )
    while ( tmpcode>=0 ){  
      l ++;
      code = code*_alphabet_size+tmpcode;
      tmpcode = str_to_int( wordsource.substr(l*_alphabet_mode, _alphabet_mode) );  
    }
  else 
      return -1;

  return code;
}

long Translator::complementary_coded_int(long codesource , short sizeword) const
{
  int i, lettre, codcompl;
  
  codcompl = 0;
  for (i=0;i<sizeword;i++)
    {
      lettre = codesource%_alphabet_size;
      if (_complementary_ok)
        lettre= this->complementary_int(lettre);
      codesource /= _alphabet_size;
      codcompl = codcompl*_alphabet_size + lettre;
    }
  return codcompl;
}


   
short Translator::isInvalid( const char * source ) const
{
  for (short i=0; i<_alphabet_mode; i++){
    const_cast< Translator* >( this )->_iter_ci = _INVc2i.find(source[i]);
    if ( _iter_ci != _INVc2i.end() )
      return _iter_ci->second;
  }

   const_cast< Translator* >( this )->_iter_si = _INVs2i.find(source);
  if ( _iter_si != _INVs2i.end() )
    return  _iter_si->second;
  
  return 0;
}

short Translator::isInvalid( const string& source ) const
{
  for (short i=0; i<_alphabet_mode; i++){
    const_cast< Translator* >( this )->_iter_ci = _INVc2i.find(source[i]);
    if ( _iter_ci != _INVc2i.end() )
      return _iter_ci->second;
  }

   const_cast< Translator* >( this )->_iter_si = _INVs2i.find(source);
  if ( _iter_si != _INVs2i.end() )
    return  _iter_si->second;
  
  return 0;
}


string Translator::vect_to_labelstrw( const vector<short>& vectsource ) const
{
  int i, sz=vectsource.size();
  string s="";
  for ( i=0; i<sz; i++ )
    s += int_to_label( vectsource[i] );
  return s;
}

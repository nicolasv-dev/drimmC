#include "Coder.h"

Coder::Coder( short order, short size )
{
  _order = order;
  _size = size;

  _code = -1;
  _sizeword = 0;

  short l,j;
  _pow_r = new long* [_size];
  for (l=0; l<_size; l++)
    _pow_r[l] = new long [_order+1];
  for (j=0; j<=_order; j++)
    _pow_r[0][j] = 0;
  int decal = 1;
  for (j=_order; j>=0; j--){
    for (l=1; l<_size; l++){
      _pow_r[l][j] =  _pow_r[l-1][j] + decal;
    }
    decal*=_size;
  }
  _pow = new long[_order+2];
  _jump = new long[_order+2];
  _pow[0] = 1;
  _jump[0] = 0;
  for (j=1; j<=_order+1; j++){
    _pow[j] = _pow[j-1] * _size;
    _jump[j] = _jump[j-1] + _pow[j];
  }
}

Coder::Coder( short order, short size,
	      long first_code, short sizeword)
{  
  _order = order;
  _size = size;

  _code = first_code;
  _sizeword = sizeword;

  short l, j;
  _pow_r = new long* [_size];
  for (l=0; l<_size; l++)
    _pow_r[l] = new long [_order+1];
  for (j=0; j<=_order; j++)
    _pow_r[0][j] = 0;
  int decal = 1;
  for (j=_order; j>=0; j--){
    for (l=1; l<_size; l++)
      _pow_r[l][j] =  _pow_r[l-1][j] + decal;    
    decal*=_size;
  }
  _pow = new long[_order+2];
  _jump = new long[_order+2];
  _pow[0] = 1;
  _jump[0] = 0;
  for (j=1; j<=_order+1; j++){
    _pow[j] = _pow[j-1] * _size;
    _jump[j] = _jump[j-1] + _pow[j];
  }
}

Coder::Coder( const Coder& c )
{
  _order = c._order;
  _size = c._size;
  _code = c._code;
  _sizeword = c._sizeword;

  short l, j;
  _pow_r = new long* [_size];
  for (l=0; l<_size; l++)
    _pow_r[l] = new long [_order+1];
  for (j=0; j<=_order; j++)
    _pow_r[0][j] = 0;
  for (j=_order; j>=0; j--)
    for (l=1; l<_size; l++)
      _pow_r[l][j] =  c._pow_r[l][j]; 
  
  _pow = new long[_order+2];
  for (j=0; j<=_order+1; j++)
    _pow[j] = c._pow[j];
  _jump = new long[_order+2];
  for (j=0; j<=_order; j++)
    _jump[j] = c._jump[j];    
}

Coder::~Coder( )
{
  short i;
  for (i=0 ; i<_size; i++)
    delete [] _pow_r[i] ;
  delete [] _pow_r ;
  delete [] _pow ;
  delete [] _jump;

}

void Coder::init( const vector<short> & X )
{
  short i;
  _code = 0;
  _sizeword = X.size();
  short decal = _order+1-_sizeword;
  for ( i=0; i<_sizeword; i++)
    _code += _pow_r[ X[i] ][ decal+i ];
  _code += _jump[_sizeword-1];
}

void Coder::init( const short * X )
{
  short i;
  _code = 0;
  _sizeword = _order+1;
  for ( i=0; i<_sizeword; i++ )
    _code += _pow_r[ *(X-_order+i) ][ i ];
  _code += _jump[_sizeword-1];
}

void Coder::restrict_init( const short * X,  short pseudo_order )
{
  short i;
  _code = 0;
  _sizeword = pseudo_order;
  short decal = _order-_sizeword;
  for ( i=0; i<_sizeword; i++)
    _code += _pow_r[ *(X-pseudo_order+i) ][ decal+i ];
  _code += _jump[_sizeword-1];
}

short Coder::pop_back()
{
  int tmp1 = _code/_size, tmp2 = _code - tmp1*_size;
  _sizeword--;
  _code = tmp1 - 1;
  return tmp2;
}

short Coder::pop_front()
{
  _sizeword--;
  int tmp = ( _code-_jump[_sizeword] )/_pow[_sizeword];
  _code = _code - _pow_r[ tmp ][ _order-_sizeword ] - _pow[ _sizeword ];
  return tmp;  
}

short Coder::compute_length() const
{
  short i = 0;
  long tmpcode = _code;
  while ( tmpcode>=0 ){
    tmpcode = _code - _jump[++i];
  }
  return i;
}

vector<long> & Coder::list_suffixed( short sizeprefix )
{
  if ( (sizeprefix+_sizeword) > (_order+1) ){
    cerr<<"sizeprefix too long!"<<endl;
    return _vect;
  }

  short i, sizeinit = _sizeword;
  _vect.clear();  

  // initial word
  for (i=0; i<sizeprefix; i++)
    this->push_front( 0 );
  // others
  while( _code<_jump[ _sizeword ] ){
    _vect.push_back( _code );
    _code += _pow[ sizeinit ];
  }
  clear();
  return _vect;
}
    
vector<long> & Coder::bound_prefixed( short sizesuffix )
{ 
  if ( (sizesuffix+_sizeword) > (_order+1) ){
    cerr<<"sizesuffix too long!"<<endl;
    return _vect;
  }

  short i;
  _vect.clear();

  // initial word
  for (i=0; i<sizesuffix; i++)
    this->push_back( 0 );
  _vect.push_back( _code );
  // last word
  _vect.push_back( _code+_pow[sizesuffix] -1 );

  return _vect;
}


/*
vector<long> & list_suffixed_by( long code, short sizeword )
{
  short i;
  
  _vect.clear();
  _code = code;
  if (sizeword == -1)
    _sizeword = this->compute_length();
  else
    _sizeword = sizeword;

  // initial word
  for (i=0; i<(_order+1 - _sizeword); i++)
    this->push_front( 0 );
  _vect.push_back( _code );
  cout<<"first code: "<<_code<<endl;
  // others
  while( _code<_jump[_order+1] ){
    _code += _pow[sizeword];
    _vect.push_back( _code );
    cout<<"code: "<<_code<<endl
  }
  clear();
  return _vect;
}
    
vector<long> & list_prefixed_by( long code, short sizeword =-1 )
{
  short i;
  
  _vect.clear();
  _code = code;
  if (sizeword == -1)
    _sizeword = this->compute_length();
  else
    _sizeword = sizeword;
  
  // initial word
  for (i=0; i<(_order+1 - _sizeword); i++)
    this->push_back( 0 );
  _vect.push_back( _code );
  // last word
_vect.push_back( _code+_pow[_order+1 - _sizeword] -1 );faux, c sizinit et pas sizeword!!!
}

*/

    
    

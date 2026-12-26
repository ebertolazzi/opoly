# OPoly MATLAB toolbox

The class `OPoly` wraps the C++ library. After installing the toolbox,
compile it once from the MATLAB command window:

```
CompileOPolyLib
```

## Usage

```
% kind = 'jacobi', 'legendre', 'chebyshev', 'laguerre', 'hermite'
p = OPoly('chebyshev');
p = OPoly('jacobi', alpha, beta);
p = OPoly('laguerre', alpha);

n = 10; x = 0:0.1:1;
y        = p.eval( n, x );      % p_n(x)
[y,yp,s] = p.eval2( n, x );     % p_n(x), p_n'(x), Sturm sign variations
[P,s]    = p.sequence( n, x );  % p_0(x), ..., p_n(x)
z        = p.zeros( n, epsi );  % zeros of p_n
[x,w]    = p.gauss( n, epsi );  % Gauss nodes and weights on [-1,1]
```

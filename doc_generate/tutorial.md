# OPoly C++ library

`opoly.hh` is a header-only library: copy it (or add `toolbox/src` to the
include path) and include it. All the classes are templates
`Class<INT,REAL>`, where `INT` is an integer type (possibly unsigned) and
`REAL` a floating point type (also a high precision number class).

## Polynomials

The classes derived from `opoly::poly` evaluate the polynomial of degree
`n` through its three-term recurrence:

- `opoly::Jacobi` (parameters \f$\alpha,\beta\f$)
- `opoly::Legendre`
- `opoly::Chebyshev`
- `opoly::Laguerre` (parameter \f$\alpha\f$)
- `opoly::Hermite`

Each `eval` overload returns the number of sign variations of the Sturm
sequence and, through its output arguments, \f$p_n(x)\f$ and optionally
\f$p'_n(x)\f$.

## Zeros and Gauss quadrature

`opoly::zeros` isolates and refines the zeros of a polynomial by Sturm
bisection; `opoly::Gauss_quadrature` uses it to compute the nodes and the
weights of Gauss-Legendre quadrature on \f$[-1,1]\f$.

```cpp
#include "opoly.hh"
#include <iostream>

int main() {
  opoly::Gauss_quadrature<unsigned,double> gq;
  double x[3], w[3];
  gq.eval( 3, 1e-15, x, w );
  for ( int i = 0; i < 3; ++i )
    std::cout << x[i] << ' ' << w[i] << '\n';
}
```

## Reference

Walter Gautschi, *Orthogonal Polynomials: Computation and Approximation*,
Oxford University Press, 2004.

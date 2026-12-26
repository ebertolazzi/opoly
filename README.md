<p align="center">
  <img src="logo.png" alt="OPoly" width="320">
</p>

<h1 align="center">OPoly</h1>

<p align="center">
  <b>A small header-only C++ library for orthogonal polynomials, with a MATLAB interface</b>
</p>

<p align="center">
  <a href="https://www.mathworks.com/matlabcentral/fileexchange/54481-opoly"><img src="https://www.mathworks.com/matlabcentral/images/matlab-file-exchange.svg" alt="File Exchange"></a>
  <img src="https://img.shields.io/badge/C%2B%2B-11-blue.svg" alt="C++11">
  <img src="https://img.shields.io/badge/CMake-3.20%2B-informational.svg" alt="CMake">
  <img src="https://img.shields.io/badge/header--only-yes-success.svg" alt="header-only">
  <a href="license.txt"><img src="https://img.shields.io/badge/license-BSD--2-lightgrey.svg" alt="BSD-2"></a>
</p>

<p align="center">
  <a href="https://ebertolazzi.github.io/opoly/">Documentation</a> ·
  <a href="https://github.com/ebertolazzi/opoly/releases">MATLAB toolbox</a> ·
  <a href="https://github.com/ebertolazzi/opoly">GitHub</a>
</p>

---

**OPoly** evaluates the classical orthogonal polynomials through their
three-term recurrence, together with the first derivative and the sign
variations of the associated Sturm sequence. It computes the zeros of the
polynomials and the nodes and weights of Gauss quadrature.

Supported families:

| Family    | C++ class                    | MATLAB                          |
|-----------|------------------------------|---------------------------------|
| Jacobi    | `opoly::Jacobi<INT,REAL>`    | `OPoly('jacobi', alpha, beta)`  |
| Legendre  | `opoly::Legendre<INT,REAL>`  | `OPoly('legendre')`             |
| Chebyshev | `opoly::Chebyshev<INT,REAL>` | `OPoly('chebyshev')`            |
| Laguerre  | `opoly::Laguerre<INT,REAL>`  | `OPoly('laguerre', alpha)`      |
| Hermite   | `opoly::Hermite<INT,REAL>`   | `OPoly('hermite')`              |

`INT` is an integer type (possibly unsigned), `REAL` a floating point type
(also a high precision number class).

## C++

The whole library is the single header [`toolbox/src/opoly.hh`](toolbox/src/opoly.hh):
add `toolbox/src` to the include path, nothing to compile, or use the
CMake target `OPoly::OPoly`.

```cpp
#include "opoly.hh"

opoly::Legendre<unsigned,double> P;
double p, dp;
unsigned s = P.eval( 5, 0.3, p, dp );  // p = P_5(0.3), dp = P_5'(0.3), s = Sturm sign variations

opoly::Gauss_quadrature<unsigned,double> gq;
double x[3], w[3];
gq.eval( 3, 1e-15, x, w );             // 3-point Gauss-Le### Build

```bash
# CMake
cmake -S . -B build && cmake --build build && ctest --test-dir build
cmake --install build --prefix /path/to/prefix

# rake (wraps CMake + Ninja)
rake build        # configure and install the header in lib/
rake run          # build and run the tests
rake debug        # Debug build with ASan + UBSan, then the tests
rake doc          # build the documentation in doc_generate/build/html
rake doc_install  # build it and copy it into docs/ (GitHub Pages)
```

### Use from CMake

```cmake
include( FetchContent )
FetchContent_Declare(
  OPoly
  GIT_REPOSITORY https://github.com/ebertolazzi/opoly.git
  GIT_TAG        master
)
FetchContent_MakeAvailable( OPoly )
target_link_libraries( my_app PRIVATE OPoly::OPoly )

# or, after installing:  find_package( OPoly REQUIRED )
```

s)
rake clean        # remove bin/
```

The documentation tools come from the conda environment described in
[`doc_generate/README-DOC.md`](doc_generate/README-DOC.md).

## MATLAB

Install the toolbox from the [releases](https://github.com/ebertolazzi/opoly/releases),
then compile the MEX file once from the command window:

```matlab
CompileOPolyLib
```

```matlab
p = OPoly('chebyshev');          % or OPoly('jacobi',alpha,beta), OPoly('laguerre',alpha)

n = 10;  x = 0:0.1:1;  epsi = 1e-14;
y        = p.eval( n, x );       % p_n(x)
[y,yp,s] = p.eval2( n, x );      % p_n(x), p_n'(x), Sturm sign variations
[P,s]    = p.sequence( n, x );   % p_0(x), p_1(x), ..., p_n(x)
z        = p.zeros( n, epsi );   % zeros of p_n
[xg,wg]  = p.gauss( n, epsi );   % Gauss nodes and weights on [-1,1]
```

## Reference

Walter Gautschi, *Orthogonal Polynomials: Computation and Approximation*,
Oxford University Press, 2004.

## Author

Enrico Bertolazzi  
Dipartimento di Ingegneria Industriale — Università degli Studi di Trento  
[enrico.bertolazzi@unitn.it](mailto:enrico.bertolazzi@unitn.it) ·
[homepage](https://e.bertolazzi.dii.unitn.it)

## License

BSD 2-clause, see [license.txt](license.txt).

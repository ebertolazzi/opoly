# OPoly

```{image} ../logo.png
:alt: OPoly
:class: spl-logo dark-light
:align: center
:width: 320px
```

<p class="spl-tagline">
A small header-only C++ library for orthogonal polynomials, with a MATLAB
interface.
</p>

**OPoly** evaluates the classical orthogonal polynomials (Jacobi, Legendre,
Chebyshev, Laguerre, Hermite) through their three-term recurrence, together
with derivatives, the Sturm sequence and its sign variations. It computes the
zeros of the polynomials and the nodes and weights of the corresponding Gauss
quadrature rules.

```cpp
#include "opoly.hh"

opoly::Legendre<unsigned,double> P;
double p, dp;
P.eval( 5, 0.3, p, dp );   // p = P_5(0.3), dp = P_5'(0.3)

opoly::Gauss_quadrature<unsigned,double> gq;
double x[3], w[3];
gq.eval( 3, 1e-15, x, w ); // 3-point Gauss-Legendre nodes and weights
```

## Explore the documentation

::::{grid} 1 2 3 3
:gutter: 3

:::{grid-item-card} {octicon}`rocket;1.5em;sd-mr-1` Getting started
:link: usage
:link-type: doc

Build with CMake or rake, use it from your project, install the MATLAB toolbox.
:::

:::{grid-item-card} {octicon}`code;1.5em;sd-mr-1` C++ API reference
:link: index_CPP
:link-type: doc

The classes of namespace `opoly`, generated from the header comments.
:::

:::{grid-item-card} {octicon}`graph;1.5em;sd-mr-1` MATLAB toolbox
:link: index_MATLAB
:link-type: doc

The MATLAB class `OPoly` (MEX wrapper of the C++ library).
:::

:::{grid-item-card} {octicon}`law;1.5em;sd-mr-1` License & author
:link: LICENSE
:link-type: doc

BSD 2-clause license. Written by Enrico Bertolazzi, University of Trento.
:::

::::

## Build in one minute

::::{tab-set}

:::{tab-item} CMake
```bash
cmake -S . -B build              # configure (Release by default)
cmake --build build              # build the tests
ctest --test-dir build           # run the test suite
cmake --install build --prefix /path/to/prefix
```
:::

:::{tab-item} rake
```bash
rake build   # configure with CMake and install the header in lib/
rake run     # build and run the tests
rake doc     # build this documentation
```
:::

:::{tab-item} FetchContent
```cmake
include( FetchContent )
FetchContent_Declare(
  OPoly
  GIT_REPOSITORY https://github.com/ebertolazzi/opoly.git
  GIT_TAG        master   # pin to a commit or tag for reproducible builds
)
FetchContent_MakeAvailable( OPoly )

target_link_libraries( my_app PRIVATE OPoly::OPoly )
```
:::

:::{tab-item} find_package
```cmake
# after `cmake --install build --prefix /path/to/prefix`
find_package( OPoly REQUIRED )   # -DCMAKE_PREFIX_PATH=/path/to/prefix
target_link_libraries( my_app PRIVATE OPoly::OPoly )
```
:::

::::

Requires CMake ≥ 3.20 and a C++11 compiler (Clang, GCC or MSVC). The library
is header-only: `OPoly::OPoly` is an `INTERFACE` target that only adds the
include path. The source code is on
[GitHub](https://github.com/ebertolazzi/opoly).

## Reference

**Walter Gautschi**, *Orthogonal Polynomials: Computation and Approximation*,
Oxford University Press, 2004.

```{toctree}
:hidden:
:maxdepth: 2

Getting started <usage>
C++ API <index_CPP>
MATLAB <index_MATLAB>
Author <author>
License <LICENSE>
```

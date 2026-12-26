# Getting started

`OPoly` is a header-only C++ library (`toolbox/src/opoly.hh`) with a MATLAB
toolbox.

- [GitHub repository](https://github.com/ebertolazzi/opoly)
- [Releases (MATLAB toolbox)](https://github.com/ebertolazzi/opoly/releases)

## C++

Requires **CMake ≥ 3.20** and a **C++11** compiler. The library is
header-only: the CMake target `OPoly::OPoly` only adds `toolbox/src` (or
`include/` once installed) to the include path. When OPoly is pulled in by
FetchContent or `add_subdirectory`, tests and install rules are disabled.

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

CMake options:

| Option | Default | Meaning |
|--------|---------|---------|
| `BUILD_TESTING` | `ON` (top level) | build the tests in `tests/` (executables in `bin/`) |
| `OPOLY_INSTALL` | `ON` (top level) | generate the install rules and CPack |
| `OPOLY_ENABLE_SANITIZERS` | `OFF` | build the tests with ASan + UBSan |

The other rake tasks: `rake debug` (Debug build with sanitizers, then the
tests), `rake cpack` (TGZ/ZIP packages), `rake clean`, `rake doc_install`
(copy the documentation into `docs/`).

## MATLAB

Install the toolbox from the releases, then compile the MEX file from the
MATLAB command window:

```
CompileOPolyLib
```

See {doc}`MATLAB toolbox <index_MATLAB>` for the class `OPoly`.

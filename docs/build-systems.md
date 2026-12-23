# Build and installation

[First program](README.md#first-program) · [Core only](core.md#building-only-the-foundation) · [Shared libraries and Python](developer.md#calling-curupixa-from-python-and-other-languages)

## Install with CMake

Start in a Curupixa checkout with CMake 3.16 or newer and a C17 compiler. This POSIX example installs static libraries in a private prefix. Set `CMAKE_INSTALL_LIBDIR` explicitly so the pkg-config path below also works on systems that default to `lib64`.

```sh
prefix="$PWD/build/install"
cmake -S . -B build/release -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX="$prefix" -DCMAKE_INSTALL_LIBDIR=lib
cmake --build build/release --parallel
ctest --test-dir build/release --output-on-failure
cmake --install build/release
export PKG_CONFIG_PATH="$prefix/lib/pkgconfig${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}"
```

In a separate CMake project, use `find_package(curupixa CONFIG REQUIRED)` and configure with `-DCMAKE_PREFIX_PATH="$prefix"`. For a shared build add `-DBUILD_SHARED_LIBS=ON` and make the installed libraries visible to your system loader. For a checkout embedded in an application, use [add_subdirectory](README.md#first-program).

| CMake target | pkg-config package |
| --- | --- |
| `curupixa::core` | `curupixa-core` |
| `curupixa::runtime` | `curupixa-runtime` |
| `curupixa::phylogenetics` | `curupixa-phylogenetics` |
| `curupixa::gene_species` | `curupixa-gene-species` |
| `curupixa::inference` | `curupixa-inference` |
| `curupixa::curupixa` | `curupixa` |

Use `pkg-config --cflags --libs --static curupixa-phylogenetics` for a static phylogenetics client or omit `--static` for shared linking. CMake and pkg-config supply the transitive dependencies.

Installed public headers live under `include/curupixa` in the prefix. The library directory contains `cmake/curupixa`, `pkgconfig` and the enabled archives or shared objects. The installed `curupixa.h` includes the enabled interfaces. [Library organisation](developer.md#library-organisation) gives the corresponding filenames.

## Comparison for this library

| Requirement | CMake | Autotools |
| --- | --- | --- |
| Fresh Git checkout | CMake and C17 compiler; no bootstrap. | Autoconf, Automake and Libtool generate the build scripts, then configure/make. |
| Embed a submodule | `add_subdirectory()` and an imported-style target carrying usage requirements. | Recursive configuration or downstream Makefile integration with component libraries. |
| Installed developer use | Exported CMake config/target plus pkg-config. | pkg-config and normal installed library/headers. |
| Static/shared and Python extension linkage | Static PIC by default; shared switch; dependencies propagated by targets. | Libtool supplies static/shared and convenience libraries; use `--with-pic` when an archive will enter a shared extension. |
| Conda, Galaxy dependency package or container prefix | Non-interactive configure/build/install with an explicit prefix; supports staging. | Non-interactive configure/make/install with an explicit prefix; supports staging. |
| Source-release archive | Compiler and CMake required by the documented workflow. | Distributed generated `configure` supports compiler/make without installing bootstrap tools. |
| Maintenance | Source/header/test lists and optional dependency switches. | Equivalent lists/switches plus generated-script bootstrap and distribution checks. |

The component targets and package names are listed in [Library organisation](developer.md#library-organisation). Historical validation below predates the component split. Both systems compile the same implementation. The recommendation follows curupixa's developer/submodule use case, rather than a numerical performance difference: both compile the same C sources. New downstream projects should use CMake. Existing Autotools integrations do not need to migrate solely for this update. OpenMP is an optional private compilation feature. The current C implementation owns its worker state and calls no OpenMP runtime functions, so installed packages do not force OpenMP discovery, consumer compiler flags or an extra C compiler in a C++-only consuming project. Applications that use OpenMP select it in their own build. Introducing OpenMP runtime calls inside the library would require updating the exported link requirements.

## Optional codecs

The dependency-free default uses raw file streams. Enable individual codecs with `CURUPIXA_ENABLE_ZLIB`, `CURUPIXA_ENABLE_BZIP2` and `CURUPIXA_ENABLE_LZMA` in CMake, or `--enable-zlib`, `--enable-bzip2` and `--enable-lzma` in Autotools. The build checks for the selected development headers and libraries and fails clearly if they are unavailable. It downloads or installs nothing. Static installed consumers inherit codec link requirements. Shared CMake consumers require the codec runtime libraries but need no codec development headers: the codec types remain private to the implementation. pkg-config places codec requirements in `Libs.private`, used with `--static`.

## Verification

CI builds static and shared libraries, runs functional tests, checks installed C17/C++17 headers and consumers, and retains an Autotools core build. The [historical verification records](history.md#local-validation) retain codec interoperability, source-release and sanitizer measurements. Their tool versions and test counts describe those dated checks, not a required local environment.

## Reproduce an Autotools release check

From a disposable source snapshot inside the project's `build/` directory, bootstrap with `autoreconf -fi`, then configure into a separate objects directory:
```sh
../source/configure --prefix="$PWD/install" --enable-zlib --enable-bzip2 --enable-lzma
make -j4
make -j4 check
make install
make -j4 distcheck DISTCHECK_CONFIGURE_FLAGS='--enable-zlib --enable-bzip2 --enable-lzma'
```
Use a prefix inside the project or the package manager's staging area during local checks. Ordinary downstream builds need neither a system installation nor administrator privileges.

## Primary references

- CMake: [subdirectory builds](https://cmake.org/cmake/help/latest/command/add_subdirectory.html) and [exported/relocatable package targets](https://cmake.org/cmake/help/latest/guide/importing-exporting/index.html).
- GNU Automake: [distribution check workflow](https://www.gnu.org/software/automake/manual/html_node/Checking-the-Distribution.html).
